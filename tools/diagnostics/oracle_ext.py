# Held-out diagnostic with base vs base + DIA-NN-1.7.12-style extended features (dumps from FASTDIA_DUMP_EXT).
import pandas as pd, numpy as np, pyarrow.csv as c, pyarrow as pa, sys
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
DEC_FRAC=7.0  # dump keeps ~1/7 of decoys
dnrep={'01':'/home/user/scoutrun/ent3/dec/report.parquet','02':'/home/user/scoutrun/ent3/dec02/report.parquet','03':'/home/user/scoutrun/ent3/dec03/report.parquet'}
hdr=open('/home/user/exp/ext_01.tsv').readline().rstrip('\n').split('\t')
excl={'mass_err_signed','ms1_ppm_signed','prot_evidence','dc_corr','dc_count','dc_matched','dc_angle'}
base=[f for f in hdr[hdr.index('qvalue')+1:] if not f.startswith('e_') and f not in excl]
ext=[f for f in hdr if f.startswith('e_')]
cache={}
def load(run):
    if run in cache: return cache[run]
    types={f:pa.float32() for f in base+ext+['score','qvalue','apex_rt']}
    t=c.read_csv(f'/home/user/exp/ext_{run}.tsv',parse_options=c.ParseOptions(delimiter='\t'),convert_options=c.ConvertOptions(column_types=types)).to_pandas()
    d=pd.read_parquet(dnrep[run],columns=['Precursor.Id','Decoy','Q.Value','RT']); d=d[(d.Decoy==0)&(d['Q.Value']<=0.01)]
    lab=pd.Series(d.RT.values,index=d['Precursor.Id'].values)
    rt=t.prec.map(lab)
    t['y']=np.where(t.decoy==1,0,np.where(rt.notna()&((t.apex_rt-rt).abs()<=0.1),1,-1))
    t['lab']=t.prec.isin(lab.index)
    cache[run]=t; return t
def ids(p,te):
    o=np.argsort(-p); dec=te.decoy.values[o]; fd=np.cumsum(dec)*DEC_FRAC/np.maximum(np.cumsum(1-dec),1)
    q=np.minimum.accumulate(fd[::-1])[::-1]; acc=np.zeros(len(p),bool); acc[o]=(q<=0.01)&(dec==0)
    return acc
out=[]; imp={}
for test in ['01','02','03']:
    tr=pd.concat([load(r) for r in ['01','02','03'] if r!=test]); tr=tr[tr.y>=0]
    te=load(test)
    row=dict(test=test)
    for name,cols in [('base',base),('base+ext',base+ext),('ext only',ext)]:
        m=HistGradientBoostingClassifier(max_iter=400,learning_rate=0.05,max_leaf_nodes=63,class_weight='balanced',random_state=0)
        m.fit(tr[cols].values,tr.y.values)
        p=m.predict_proba(te[cols].values)[:,1]
        acc=ids(p,te); n=int(acc.sum()); e=int((acc&(te.entrap==1)).sum())
        hard=te[(te.y==1)&(te.qvalue>0.01)]; hd=te[te.decoy==1]
        ph=p[te.index.isin(hard.index)] if False else m.predict_proba(hard[cols].values)[:,1]
        pdc=p[te.decoy.values==1]; top=np.sort(pdc)[-min(3000,len(pdc)):]
        auc=roc_auc_score(np.r_[np.ones(len(ph)),np.zeros(len(top))],np.r_[ph,top])
        row[name]=f'{n} (FDP {100*2*e/max(n,1):.2f}%, hard AUC {auc:.3f})'
        if name=='base+ext':
            rng=np.random.default_rng(0); smp=pd.concat([hard.sample(min(4000,len(hard)),random_state=0), hd.loc[hd.index[np.argsort(pdc)[-3000:]]]])
            ys=(smp.decoy==0).astype(int).values; b0=roc_auc_score(ys,m.predict_proba(smp[cols].values)[:,1])
            for f in cols:
                X=smp[cols].values.copy(); j=cols.index(f); X[:,j]=rng.permutation(X[:,j])
                imp.setdefault(f,[]).append(b0-roc_auc_score(ys,m.predict_proba(X)[:,1]))
    out.append(row); print(row,flush=True)
print(pd.DataFrame(out).to_string())
I=pd.Series({k:np.mean(v) for k,v in imp.items()}).sort_values(ascending=False)
print(I.head(25).round(4).to_string()); I.to_csv('/home/user/exp/oracle_ext_importance.csv')
