# Mutated decoy FASTA, DIA-NN 1.7.12's rule (src/diann.cpp, MutateAAto, CC BY 4.0): in every tryptic
# segment, the 2nd residue and the 2nd-to-last residue are replaced via GAVLIFMPWSCTYHKRQEND -> LLLVVLLLLTSSSSLLNDQE.
# The table never produces K, R or P, so cleavage sites are kept.
import sys
FROM, TO = "GAVLIFMPWSCTYHKRQEND", "LLLVVLLLLTSSSSLLNDQE"
MUT = dict(zip(FROM, TO))
def mutate_seg(s):
    s = list(s)
    if len(s) >= 3:
        for i in {1, len(s) - 2}:
            s[i] = MUT.get(s[i], s[i])
    return "".join(s)
def mutate_protein(seq):
    out, seg = [], []
    for i, c in enumerate(seq):
        seg.append(c)
        if c in "KR" and not (i + 1 < len(seq) and seq[i + 1] == "P"):
            out.append(mutate_seg(seg)); seg = []
    if seg: out.append(mutate_seg(seg))
    return "".join(out)
src, dst = sys.argv[1], sys.argv[2]
name, seq = None, []
with open(src) as f, open(dst, "w") as o:
    def flush():
        if name is not None: o.write(f">DECOY_{name.split()[0]}\n{mutate_protein(''.join(seq))}\n")
    for line in f:
        line = line.rstrip()
        if line.startswith(">"): flush(); name, seq = line[1:], []
        elif line: seq.append(line.strip())
    flush()
