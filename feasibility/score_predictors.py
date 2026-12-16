#!/usr/bin/env python3
"""Prediction accuracy vs observed HeLa data, on precursors identified at 1% by DIA-NN with BOTH libraries.
usage: score.py report_diann.parquet report_apd.parquet diann_lib.parquet apd_lib.tsv run.mzML out_prefix"""
import sys, numpy as np, pandas as pd
from pyteomics import mzml
rep_d, rep_a, lib_d, lib_a, run, outp = sys.argv[1:7]
def ids(p):
    r = pd.read_parquet(p)
    r = r[(r['Q.Value'] <= 0.01) & (r.get('Decoy', 0) == 0)] if 'Decoy' in r else r[r['Q.Value'] <= 0.01]
    return r[['Precursor.Id','Modified.Sequence','Precursor.Charge','RT']].drop_duplicates('Precursor.Id')
rd, ra = ids(rep_d), ids(rep_a)
common = rd.merge(ra[['Precursor.Id','RT']], on='Precursor.Id', suffixes=('','_apd'))
print(f"IDs diann-lib {len(rd)}, apd-lib {len(ra)}, both {len(common)}; apex RT agreement median |d| "
      f"{np.median(np.abs(common.RT-common.RT_apd))*60:.1f} s")
keys = set(zip(common['Modified.Sequence'], common['Precursor.Charge'].astype(int)))
cols = ['Modified.Sequence','Precursor.Charge','Precursor.Mz','RT','Product.Mz','Relative.Intensity','Fragment.Type','Fragment.Series.Number','Fragment.Charge','Fragment.Loss.Type']
ld = pd.read_parquet(lib_d, columns=cols)
ld = ld[[k in keys for k in zip(ld['Modified.Sequence'], ld['Precursor.Charge'].astype(int))]]
la = pd.concat([c[[k in keys for k in zip(c['Modified.Sequence'], c['Precursor.Charge'].astype(int))]]
                for c in pd.read_csv(lib_a, sep='\t', usecols=cols, chunksize=2_000_000)])
for L in (ld, la): L['Precursor.Charge'] = L['Precursor.Charge'].astype(int)
# ---------------- RT
def rt_stats(lib, name):
    pr = lib.groupby(['Modified.Sequence','Precursor.Charge'])['RT'].first().rename('pred').reset_index()
    m = common.merge(pr, on=['Modified.Sequence','Precursor.Charge'])
    x, y = m['pred'].values, m['RT'].values
    # monotone calibration: binned medians, linear interpolation (what a search engine does)
    q = np.quantile(x, np.linspace(0, 1, 41)); xb, yb = [], []
    for a, b in zip(q[:-1], q[1:]):
        s = (x >= a) & (x <= b)
        if s.sum() > 5: xb.append(np.median(x[s])); yb.append(np.median(y[s]))
    fit = np.interp(x, xb, yb); e = np.abs(y - fit) * 60
    r = np.corrcoef(x, y)[0, 1]; rs = pd.Series(x).rank().corr(pd.Series(y).rank())
    return dict(predictor=name, n=len(m), pearson_r=round(r, 4), spearman=round(rs, 4),
                median_abs_err_s=round(np.median(e), 1), p95_abs_err_s=round(np.quantile(e, .95), 1),
                window95_pct_gradient=round(2*np.quantile(e, .95)/60/(y.max()-y.min())*100, 2))
rts = pd.DataFrame([rt_stats(ld, 'DIA-NN'), rt_stats(la, 'AlphaPeptDeep')])
print(rts.to_string(index=False))
# ---------------- MS2: observed at apex
spec = []
for s in mzml.read(run):
    if s.get('ms level') != 2: continue
    p = s['precursorList']['precursor'][0]; iw = p['isolationWindow']
    c = float(iw['isolation window target m/z']); lo = c - float(iw.get('isolation window lower offset', 0)); hi = c + float(iw.get('isolation window upper offset', 0))
    rt = float(s['scanList']['scan'][0]['scan start time'])
    spec.append((rt, lo, hi, s['m/z array'], s['intensity array']))
print(len(spec), 'MS2 spectra')
rt_arr = np.array([x[0] for x in spec]); lo_arr = np.array([x[1] for x in spec]); hi_arr = np.array([x[2] for x in spec])
def frag_key(df):
    return list(zip(df['Fragment.Type'], df['Fragment.Series.Number'].astype(int), df['Fragment.Charge'].astype(int)))
gd = {k: g for k, g in ld[ld['Fragment.Loss.Type'].isin(['noloss','unknown',''])].groupby(['Modified.Sequence','Precursor.Charge'])}
ga = {k: g for k, g in la.groupby(['Modified.Sequence','Precursor.Charge'])}
res = []
PPM = 10e-6
for _, row in common.iterrows():
    k = (row['Modified.Sequence'], int(row['Precursor.Charge']))
    if k not in gd or k not in ga: continue
    a, b = gd[k], ga[k]
    mzp = a['Precursor.Mz'].iloc[0]
    cand = np.flatnonzero((lo_arr <= mzp) & (hi_arr >= mzp))
    if len(cand) == 0: continue
    j = cand[np.argsort(np.abs(rt_arr[cand] - row['RT']))[:3]]  # apex scan and its nearest neighbours in the window
    fr = {}
    for df in (a, b):
        for kk, mz in zip(frag_key(df), df['Product.Mz'].values): fr[kk] = mz
    keys_ = list(fr); mzs = np.array([fr[x] for x in keys_])
    obs = np.zeros(len(keys_))
    for jj in j:
        m, it = spec[jj][3], spec[jj][4]
        if len(m) == 0: continue
        idx = np.searchsorted(m, mzs); 
        for t in range(len(keys_)):
            best = 0.0
            for q in (idx[t]-1, idx[t]):
                if 0 <= q < len(m) and abs(m[q]-mzs[t]) <= PPM*mzs[t]: best = max(best, it[q])
            obs[t] += best
    if obs.sum() <= 0 or (obs > 0).sum() < 3: continue
    def vec(df):
        d = dict(zip(frag_key(df), df['Relative.Intensity'].values)); return np.array([d.get(x, 0.0) for x in keys_])
    out = {}
    for name, df in (('DIA-NN', a), ('AlphaPeptDeep', b)):
        p = vec(df)
        cos = p @ obs / (np.linalg.norm(p) * np.linalg.norm(obs))
        sp, so = np.sqrt(p), np.sqrt(obs)
        cs = sp @ so / (np.linalg.norm(sp) * np.linalg.norm(so))
        out[name + '_cos'] = cos; out[name + '_SA'] = 1 - 2 * np.arccos(min(1, cs)) / np.pi
        top = np.argsort(-p)[:6]; out[name + '_top6_obs_frac'] = obs[top].sum() / obs.sum()
    res.append(out)
R = pd.DataFrame(res)
print(f"MS2 scored precursors: {len(R)}")
summ = []
for name in ('DIA-NN', 'AlphaPeptDeep'):
    summ.append(dict(predictor=name, median_cosine=round(R[name+'_cos'].median(), 3), median_SA_sqrt=round(R[name+'_SA'].median(), 3),
                     frac_cos_ge_0_9=round((R[name+'_cos'] >= 0.9).mean(), 3),
                     median_top6_obs_fraction=round(R[name+'_top6_obs_frac'].median(), 3)))
summ = pd.DataFrame(summ); print(summ.to_string(index=False))
print("AlphaPeptDeep better cosine in", round((R['AlphaPeptDeep_cos'] > R['DIA-NN_cos']).mean(), 3), "of precursors")
rts.to_csv(outp + '_rt.tsv', sep='\t', index=False); summ.to_csv(outp + '_ms2.tsv', sep='\t', index=False); R.to_csv(outp + '_ms2_per_precursor.tsv', sep='\t', index=False)
