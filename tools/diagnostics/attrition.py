import sys, re, numpy as np, pandas as pd
sys.path.insert(0,'/home/user/scripts'); from inprot_real import realset
strip=lambda s: re.sub(r'[^A-Z]','',re.sub(r'\(.*?\)|\[.*?\]','',s).upper())
t=pd.read_csv('/home/user/trace/trace_01.tsv',sep='\t'); t=t[t.decoy==0]
t['key']=list(zip(t.sequence.map(strip),t.charge,t.sequence.str.count('m')+t.sequence.str.count('UniMod:35')))
dn=pd.read_parquet('/home/user/inprot/dn/report.parquet',columns=['Modified.Sequence','Stripped.Sequence','Precursor.Charge','Q.Value','Decoy','RT'])
dn=dn[(dn.Decoy==0)&(dn['Q.Value']<=0.01)]
dn['key']=list(zip(dn['Stripped.Sequence'],dn['Precursor.Charge'],dn['Modified.Sequence'].str.count('UniMod:35')))
dn=dn.drop_duplicates('key')
SN=pd.read_csv('/mnt/user-data/uploads/mzml/20261216_180105__samples_1_2_3_250pg_Report.tsv',sep='\t',usecols=['R.FileName','EG.IsDecoy','PEP.StrippedSequence','FG.Charge','EG.Qvalue'])
SN=SN[(~SN['EG.IsDecoy'].astype(bool))&(SN['EG.Qvalue']<=0.01)&SN['R.FileName'].str.contains('_01')]
ks=set(zip(SN['PEP.StrippedSequence'],SN['FG.Charge']))
REAL=realset(); dn=dn[dn['Stripped.Sequence'].isin(REAL)]
dn['agreed']=[(k[0],k[1]) in ks for k in dn.key]
T={k:r for k,r in zip(t.key,t.itertuples())}
print('fastdia final 1%:',(t.final_q<=0.01).sum())
def bucket(r, rt):
    if r is None: return '0 no candidate peak at all'
    cr=[float(x) for x in str(r.c_rts).split(',')]
    if r.final_q<=0.01: return 'found'
    if not any(abs(x-rt)<=0.1 for x in cr): return '1a right peak not among the 3 candidates'
    if r.s1_rt<0 or abs(r.s1_rt-rt)>0.1: return '1b stage 1 picked another candidate'
    if r.competed: return '2 removed by competition'
    if not r.stage2: return '3 right peak, q > 0.3, never enters stage 2'
    return '4 right peak, in stage 2, final q > 1%'
for name,sub in [('agreed (DIA-NN and Spectronaut)',dn[dn.agreed]),('DIA-NN only',dn[~dn.agreed])]:
    b=[]
    for k,rt in zip(sub.key,sub.RT):
        r=T.get(k)
        b.append(bucket(r,rt))
    c=pd.Series(b).value_counts().sort_index(); miss=c.drop('found',errors='ignore').sum()
    print(f'\n{name}: {len(sub)}, found {c.get("found",0)}, missed {miss}')
    for k,v in c.items():
        if k!='found': print(f'  {k}: {v} ({100*v/miss:.0f}%)')
    if name=='DIA-NN only':
        globals()['dnonly_b']=b; globals()['dnonly']=sub
# extra: stage-2-in misses, final q distribution
print()
for name,sub in [('agreed',dn[dn.agreed]),('DIA-NN only',dn[~dn.agreed])]:
    qs=[]
    for k,rt in zip(sub.key,sub.RT):
        r=T.get(k)
        if r is not None and bucket(r,rt).startswith('3'): qs.append(r.s1c_q)
    qs=pd.Series(qs); print(name,'bucket 3 stage-1 q:',{f'{a}-{b}':int(((qs>a)&(qs<=b)).sum()) for a,b in [(0.3,0.5),(0.5,0.8),(0.8,1.01)]})
