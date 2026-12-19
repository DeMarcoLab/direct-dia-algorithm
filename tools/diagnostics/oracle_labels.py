# Diagnostic: train on fastdia features with DIA-NN (or Spectronaut) IDs as labels on two runs, test on the third.
import pandas as pd, numpy as np, pyarrow as pa, pyarrow.compute as pc, pyarrow.csv as c, sys, re
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
LABEL=sys.argv[1] if len(sys.argv)>1 else 'diann'
rng=np.random.default_rng(0)
files={'01':'/home/user/exp/f9best.tsv','02':'/home/user/exp/f9best_02.tsv','03':'/home/user/exp/f9best_03.tsv'}
dnrep={'01':'/home/user/scoutrun/ent3/dec/report.parquet','02':'/home/user/scoutrun/ent3/dec02/report.parquet','03':'/home/user/scoutrun/ent3/dec03/report.parquet'}
hdr=open(files['01']).readline().rstrip('\n').split('\t')
feats=hdr[hdr.index('qvalue')+1:]
excl={'mass_err_signed','ms1_ppm_signed','prot_evidence','dc_corr','dc_count','dc_matched','dc_angle'}
use=[f for f in feats if f not in excl]
sn=None
if LABEL=='spectronaut':
    sn=pd.read_csv('/mnt/user-data/uploads/mzml/20261216_180105__samples_1_2_3_250pg_Report.tsv',sep='\t',usecols=['R.FileName','EG.ModifiedSequence','FG.Charge','EG.Qvalue','EG.IsDecoy','EG.ApexRT'])
    sn=sn[~sn['EG.ModifiedSequence'].str.contains('Leu->')&(sn['EG.IsDecoy']==False)&(sn['EG.Qvalue']<=0.01)]
    sn['pid']=sn['EG.ModifiedSequence'].str.replace('[Carbamidomethyl (C)]','(UniMod:4)',regex=False).str.strip('_')+sn['FG.Charge'].astype(str)
def labels(run):
    if LABEL=='diann':
        d=pd.read_parquet(dnrep[run],columns=['Precursor.Id','Decoy','Q.Value','RT'])
        d=d[(d.Decoy==0)&(d['Q.Value']<=0.01)]
        return pd.Series(d.RT.values,index=d['Precursor.Id'].values)
    s=sn[sn['R.FileName']=='HeLa_250pg_'+run]
    return pd.Series(s['EG.ApexRT'].values,index=s.pid.values)
def load(run, keep_all=False):
    lab=labels(run); want=pa.array(list(lab.index))
    parts=[]
    with c.open_csv(files[run],parse_options=c.ParseOptions(delimiter='\t'),read_options=c.ReadOptions(block_size=1<<26)) as rd:
        for b in rd:
            if keep_all: parts.append(b.select(['prec','decoy','entrap','apex_rt','qvalue']+use).to_pandas()); continue
            isdec=pc.equal(b.column('decoy'),1)
            r=pa.array(rng.random(b.num_rows)<0.1)
            keep=pc.or_(pc.and_(pc.invert(isdec),pc.is_in(b.column('prec'),value_set=want)), pc.and_(isdec,r))
            parts.append(b.filter(keep).select(['prec','decoy','entrap','apex_rt','qvalue']+use).to_pandas())
    t=pd.concat(parts,ignore_index=True)
    pos=(t.decoy==0)&t.prec.isin(lab.index)
    rt=t.prec.map(lab)
    t['y']=np.where(t.decoy==1,0,np.where(pos&((t.apex_rt-rt).abs()<=0.1),1,-1))
    return t,lab
def qvals(score,decoy):
    o=np.argsort(-score); d=decoy[o]; fd=np.cumsum(d)/np.maximum(np.cumsum(1-d),1)
    q=np.minimum.accumulate(fd[::-1])[::-1]; out=np.empty_like(q); out[o]=q; return out
res=[]; imps=[]
for test in ['01','02','03']:
    tr=pd.concat([load(r)[0] for r in ['01','02','03'] if r!=test]); tr=tr[tr.y>=0]
    m=HistGradientBoostingClassifier(max_iter=400,learning_rate=0.05,max_leaf_nodes=63,class_weight='balanced',random_state=0)
    m.fit(tr[use].values,tr.y.values)
    te,lab=load(test,keep_all=True)
    p=m.predict_proba(te[use].values)[:,1]
    q=qvals(p,te.decoy.values.astype(int))
    acc=(te.decoy==0)&(q<=0.01)
    n=int(acc.sum()); e=int((acc&(te.entrap==1)).sum())
    own=int(((te.decoy==0)&(te.qvalue<=0.01)).sum())
    inlab=int((acc&te.prec.isin(lab.index)).sum())
    pos=te[(te.y==1)]; rec=float(acc[te.y==1].mean())
    # AUC positives vs decoys on test, and permutation importance on a sample
    # hard cases: labelled peptides fastdia misses vs the decoys the model ranks highest
    hp=te[(te.y==1)&(te.qvalue>0.01)]
    pd_=p[te.decoy.values==1]; thr=np.sort(pd_)[-5000]
    hd=te[(te.decoy==1)&(p>=thr)]
    smp=pd.concat([hp.sample(min(5000,len(hp)),random_state=0), hd])
    ys=(smp.decoy==0).astype(int).values; base=roc_auc_score(ys,m.predict_proba(smp[use].values)[:,1])
    for f in use:
        X=smp[use].values.copy(); X[:,use.index(f)]=rng.permutation(X[:,use.index(f)])
        imps.append((test,f,base-roc_auc_score(ys,m.predict_proba(X)[:,1])))
    res.append(dict(hard_pos=len(hp),labels=len(lab),labelled_same_peak=int((te.y==1).sum()),ids_1pct=n,entrap_fdp=round(100*2*e/max(n,1),2),fastdia_own=own,overlap_with_labels=inlab,recall_of_labels=round(rec,3),auc=round(base,4)))
    print(res[-1],flush=True)
print(pd.DataFrame(res).to_string())
I=pd.DataFrame(imps,columns=['test','feature','auc_drop']).groupby('feature').auc_drop.mean().sort_values(ascending=False)
print(I.head(20).round(4).to_string())
I.to_csv(f'/home/user/exp/oracle_importance_{LABEL}.csv')
