# Network study (Alex, 2026-12-18): which peaks turn from excluded to included, and why.
# Truth = DIA-NN (q<=1%) AND Spectronaut (q<=1%) on the same run; false = decoys. Train on 02+03, test on 01.
import sys, os, numpy as np, pandas as pd, torch, torch.nn as nn
sys.path.insert(0, '/home/user/scripts'); from inprot_real import realset
torch.manual_seed(0); np.random.seed(0); torch.set_num_threads(4)
NET = '/home/user/net'; TF, WW = 12, 15
REAL = realset(); r_ent = 0.595
SN = pd.read_csv('/mnt/user-data/uploads/mzml/20261216_180105__samples_1_2_3_250pg_Report.tsv', sep='\t',
                 usecols=['R.FileName', 'EG.IsDecoy', 'PEP.StrippedSequence', 'FG.Charge', 'EG.Qvalue'])
SN = SN[(~SN['EG.IsDecoy'].astype(bool)) & (SN['EG.Qvalue'] <= 0.01)]
def strip(s): import re; return re.sub(r'[^A-Z]', '', re.sub(r'\(.*?\)|\[.*?\]', '', s).upper())
def load(run):
    meta = pd.read_csv(f'{NET}/rich_{run}.tsv', sep='\t')
    D = int(meta.columns[-1].split('=')[1]); meta = meta.iloc[:, :-1]
    X = np.fromfile(f'{NET}/rich_{run}.bin', dtype=np.float32).reshape(-1, D)
    dn = pd.read_parquet(f'/home/user/inprot/dn{"" if run == "01" else run}/report.parquet', columns=['Stripped.Sequence', 'Precursor.Charge', 'Q.Value', 'Decoy'])
    dn = dn[(dn.Decoy == 0) & (dn['Q.Value'] <= 0.01)]
    kd = set(zip(dn['Stripped.Sequence'], dn['Precursor.Charge']))
    sn = SN[SN['R.FileName'].str.contains(f'_{run}')]
    ks = set(zip(sn['PEP.StrippedSequence'], sn['FG.Charge']))
    meta['strip'] = meta.sequence.map(strip)
    key = list(zip(meta.strip, meta.charge))
    meta['dn'] = [k in kd for k in key]; meta['sn'] = [k in ks for k in key]
    meta['entrap'] = (meta.decoy == 0) & ~meta.strip.isin(REAL)
    meta['pos'] = meta.dn & meta.sn & ~meta.entrap & (meta.decoy == 0)
    return X, meta
def prep(X, mu=None, sd=None):
    frag = np.log1p(np.clip(X[:, :TF * WW], 0, None)).reshape(-1, TF, WW)
    ms1 = np.log1p(np.clip(X[:, TF * WW:TF * WW + 3 * WW], 0, None)).reshape(-1, 3, WW)
    lib = X[:, TF * WW + 3 * WW:TF * WW + 3 * WW + TF]
    sc = X[:, TF * WW + 3 * WW + TF:]
    fm = frag.max(axis=(1, 2), keepdims=True) + 1e-6; mm = ms1.max(axis=(1, 2), keepdims=True) + 1e-6
    A = np.concatenate([(frag / fm).reshape(len(X), -1), (ms1 / mm).reshape(len(X), -1), lib, fm[:, 0], mm[:, 0]], 1)
    if mu is None: mu, sd = sc.mean(0), sc.std(0) + 1e-6
    S = np.clip((sc - mu) / sd, -8, 8)
    return np.concatenate([A, S], 1).astype(np.float32), mu, sd
def qvals(score, decoy):
    o = np.argsort(-score); d = decoy[o]; fdr = np.cumsum(d) / np.maximum(np.cumsum(1 - d), 1)
    q = np.minimum.accumulate(fdr[::-1])[::-1]; out = np.empty_like(q); out[o] = q; return out
def report(name, score, m):
    q = qvals(score, m.decoy.values); t = (m.decoy.values == 0) & (q <= 0.01)
    ent = m.entrap.values[t].sum(); n = t.sum()
    cons = m.pos.values; print(f'{name}: {n} targets at 1% (entrap FDP {100*ent*(1+1/r_ent)/max(n,1):.2f}%), '
          f'consensus {cons[t].sum()} of {cons.sum()}, DIA-NN {m.dn.values[t].sum()}')
    return q
Xa, ma = load('02'); Xb, mb = load('03'); Xt, mt = load('01')
Xtr = np.concatenate([Xa, Xb]); mtr = pd.concat([ma, mb], ignore_index=True)
Ptr, mu, sd = prep(Xtr); Pte, _, _ = prep(Xt, mu, sd)
use = (mtr.pos | (mtr.decoy == 1)).values
y = mtr.pos.values[use].astype(np.float32); Xu = torch.tensor(Ptr[use]); yu = torch.tensor(y)
print('train rows', use.sum(), 'positives', int(y.sum()), '| test rows', len(mt), 'consensus', int(mt.pos.sum()))
report('fastdia own score (run 01)', mt.score.values, mt)
mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
nsc = Xt.shape[1] - (TF * WW + 3 * WW + TF)
cols = np.arange(Pte.shape[1]) if mode == 'all' else np.arange(Pte.shape[1] - nsc, Pte.shape[1])
net = nn.Sequential(nn.Linear(len(cols), 256), nn.ReLU(), nn.Dropout(0.2), nn.Linear(256, 128), nn.ReLU(), nn.Dropout(0.2), nn.Linear(128, 1))
opt = torch.optim.Adam(net.parameters(), 1e-3, weight_decay=1e-5); lf = nn.BCEWithLogitsLoss(pos_weight=torch.tensor((1 - y).sum() / y.sum()))
Xc = Xu[:, cols]
for ep in range(int(os.environ.get('EP', 6))):
    net.train(); perm = torch.randperm(len(Xc))
    for b in range(0, len(Xc), 1024):
        i = perm[b:b + 1024]; opt.zero_grad(); l = lf(net(Xc[i]).squeeze(1), yu[i]); l.backward(); opt.step()
net.eval()
with torch.no_grad(): s = net(torch.tensor(Pte[:, cols])).squeeze(1).numpy()
report(f'network ({mode}, trained on 02+03)', s, mt)
q0 = qvals(mt.score.values, mt.decoy.values); q1 = qvals(s, mt.decoy.values)
flip = (mt.decoy.values == 0) & (q0 > 0.01) & (q1 <= 0.01); lost = (mt.decoy.values == 0) & (q0 <= 0.01) & (q1 > 0.01)
print(f'flipped in: {flip.sum()} (consensus {mt.pos.values[flip].sum()}, entrapment {mt.entrap.values[flip].sum()}), flipped out: {lost.sum()}')
if mode == 'all' and flip.sum() > 0:
    # integrated gradients from a decoy-median baseline, summed by input group, for the flipped-in peaks
    x = torch.tensor(Pte[flip]); base = torch.tensor(np.median(Pte[mt.decoy.values == 1], 0))[None]
    ig = torch.zeros_like(x)
    for a in np.linspace(0.05, 1, 20):
        z = (base + a * (x - base)).requires_grad_(True); net(z).sum().backward(); ig += z.grad
    ig = (ig / 20 * (x - base)).detach().numpy().mean(0)
    names = feat_names = open('/home/user/net/feature_names.txt').read().split()
    o = 0; g = {}
    fr = ig[:TF * WW].reshape(TF, WW); o = TF * WW
    for j in range(TF): g[f'fragment rank {j+1} trace'] = fr[j].sum()
    for t in range(WW): g[f'all fragments at scan {t-7:+d}'] = fr[:, t].sum()
    g['MS1 isotope traces'] = ig[o:o + 3 * WW].sum(); o += 3 * WW
    g['library intensities'] = ig[o:o + TF].sum(); o += TF
    g['fragment total (log max)'] = ig[o]; g['MS1 total (log max)'] = ig[o + 1]; o += 2
    for a, n in enumerate(names): g[n] = ig[o + a]
    s = pd.Series(g).sort_values(key=abs, ascending=False)
    print('attribution (flipped-in peaks, mean IG vs decoy median):'); print(s.head(25).round(3).to_string())
