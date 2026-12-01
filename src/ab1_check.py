"""Check Sanger reads (.ab1) of pJET clones against ordered gBlock designs.
Per read: strand-resolved local alignment to the WT and MUT designs; mismatches/indels with Phred Q inside the
assay-amplicon window. Usage: python ab1_check.py designs.fasta reads_dir"""
import glob, os, sys
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

GENES = ("HH1", "HH3", "HH4")
AMP = {"HH1": (31, 219), "HH3": (31, 180), "HH4": (31, 295)}  # assay-primer amplicon window on the gBlock (1-based)
MAX_AB1_BYTES = 5_000_000                                     # refuse oversized/unexpected files
IUPAC = set("ACGTRYSWKMBDHVN")

def read_fasta(p):
    d, k = {}, None
    with open(p) as fh:
        for l in fh:
            l = l.strip()
            if not l: continue
            if l.startswith(">"):
                k = l[1:].split()[0].split("|")[0]; d[k] = ""
            elif k is None:
                raise ValueError("sequence before first header")
            else:
                d[k] += l.upper()
    if not d: raise ValueError("no sequences in FASTA")
    for k, v in d.items():
        if not v or set(v) - IUPAC: raise ValueError(f"invalid or empty sequence: {k}")
    return d

def make_aligner():
    a = PairwiseAligner(); a.mode = "local"
    a.match_score, a.mismatch_score = 2, -3
    a.open_gap_score, a.extend_gap_score = -6, -2
    return a

def detect_gene(name):
    hits = [g for g in GENES if g in name]
    if len(hits) != 1:
        raise ValueError(f"cannot assign exactly one gene (HH1/HH3/HH4) from read name: {name!r}")
    return hits[0]

def align_read(ref, read, qual, aligner):
    """Return (score, diffs, ref_span, read_span); diffs = list of (type, refpos1, refbase, readbase, Q)."""
    if len(read) != len(qual): raise ValueError("read and quality lengths differ")
    aln = aligner.align(ref, read)[0]
    diffs = []
    rb, qb = aln.aligned
    prev_r, prev_q = None, None
    for (r0, r1), (q0, q1) in zip(rb, qb):
        if prev_r is not None:
            if r0 > prev_r:   # reference bases missing in read -> deletion
                diffs.append(("DEL", prev_r + 1, ref[prev_r:r0], "-", min(qual[max(prev_q - 1, 0):prev_q + 1])))
            if q0 > prev_q:   # extra read bases -> insertion
                diffs.append(("INS", prev_r + 1, "-", read[prev_q:q0], min(qual[prev_q:q0])))
        for i in range(r1 - r0):
            if ref[r0 + i] != read[q0 + i]:
                diffs.append(("SUB", r0 + i + 1, ref[r0 + i], read[q0 + i], qual[q0 + i]))
        prev_r, prev_q = r1, q1
    return aln.score, diffs, (rb[0][0] + 1, rb[-1][1]), (qb[0][0] + 1, qb[-1][1])

def load_read(path):
    if os.path.getsize(path) > MAX_AB1_BYTES: raise ValueError(f"file too large: {path}")
    r = SeqIO.read(path, "abi")
    base = os.path.basename(path)
    name = (base.split("-", 1)[1] if "-" in base else base)[:-4]
    return name, str(r.seq).upper(), list(r.letter_annotations["phred_quality"])

def best_alignment(ref, gene, seq, q, aligner):
    best = None
    for strand, (sq, qq) in (("+", (seq, q)), ("-", (str(Seq(seq).reverse_complement()), q[::-1]))):
        for k, v in ref.items():
            if not k.startswith(gene): continue
            s, d, rs, qs = align_read(v, sq, qq, aligner)
            if best is None or s > best[0]: best = (s, k, d, rs, qs, strand)
    if best is None: raise ValueError(f"no reference entries start with {gene}")
    return best

def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2: print(__doc__); return 2
    ref_path, reads_dir = argv
    if not os.path.isdir(reads_dir): print(f"not a directory: {reads_dir}"); return 2
    ref = read_fasta(ref_path); al = make_aligner(); failures = 0
    for p in sorted(glob.glob(os.path.join(reads_dir, "*.ab1"))):
        try:
            name, seq, q = load_read(p); gene = detect_gene(name)
            s, k, d, rs, qs, strand = best_alignment(ref, gene, seq, q, al)
        except Exception as e:   # one bad file must not stop the batch
            failures += 1; print(f"SKIPPED {os.path.basename(p)}: {e}"); continue
        a0, a1 = AMP[gene]
        print(f"{name}: best={k} strand={strand} score={s:.0f} ref{tuple(map(int, rs))} nQ>=30={sum(x >= 30 for x in q)}")
        for t in [t for t in d if a0 <= int(t[1]) <= a1]:
            print("    ", (t[0], int(t[1]), t[2], t[3], int(t[4])))
    return 1 if failures else 0

if __name__ == "__main__":
    sys.exit(main())
