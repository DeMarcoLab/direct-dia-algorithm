# Foreign-proteome entrapment FDP (Arabidopsis in a human sample). A precursor is entrapment if all its
# proteins are _ARATH and its stripped peptide is not in the human target digest (library).
# Combined estimator (Wen et al. 2025): FDP = N_e * (1 + 1/r) / N, r = entrapment / human target precursors.
import sys, re, pandas as pd, pyarrow.parquet as pq
lib = pq.read_table('/home/user/fdlibs/sp_ath.d39ddbbd12.parquet', columns=['Precursor.Id','Stripped.Sequence','Protein.Ids','Decoy']).to_pandas()
lib = lib[lib.Decoy == 0].drop_duplicates('Precursor.Id')
ATH = {l.split('|')[1] for l in open('/mnt/user-data/uploads/mzml/uniprotkb_proteome_UP000006548_AND_revi_2026_12_18.fasta') if l.startswith('>')}
ath_only = lib['Protein.Ids'].str.split(';').map(lambda L: all(x in ATH for x in L))
human_pep = set(lib.loc[~ath_only, 'Stripped.Sequence'])
ent_pep = set(lib.loc[ath_only, 'Stripped.Sequence']) - human_pep
r = lib['Stripped.Sequence'].isin(ent_pep).sum() / (~lib['Stripped.Sequence'].isin(ent_pep)).sum()
print(f'r = {r:.3f}')
strip = lambda s: re.sub(r'\(.*?\)|\[.*?\]', '', s)
for f in sys.argv[1:]:
    d = pd.read_parquet(f) if f.endswith('.parquet') else pd.read_csv(f, sep='\t')
    if 'Decoy' in d: d = d[d.Decoy == 0]
    if 'decoy' in d: d = d[d.decoy == 0]
    qc = 'Q.Value' if 'Q.Value' in d else 'qvalue'
    pc = 'Precursor.Id' if 'Precursor.Id' in d else 'precursor_id'
    sc = 'Stripped.Sequence' if 'Stripped.Sequence' in d else 'stripped_sequence'
    d = d.sort_values(qc).drop_duplicates(pc)
    pep = d[sc]
    d = d.assign(e=pep.isin(ent_pep))
    n1 = d[d[qc] <= 0.01]; fdp = n1.e.sum() * (1 + 1 / r) / max(len(n1), 1)
    best = 0
    for q in sorted(d[qc].unique()):
        s = d[d[qc] <= q]
        if s.e.sum() * (1 + 1 / r) / len(s) <= 0.01: best = (~s.e).sum()
    print(f'{f}: nominal 1% {len(n1)} (entrap {n1.e.sum()}, FDP {100*fdp:.2f}%) | at real 1%: {best} human precursors')
