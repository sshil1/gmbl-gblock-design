"""Deterministic design of the six HH1/HH3/HH4 assay-surrogate gBlock cores (Kumar et al. 2020 assays).

Each core = 30 bp flank + assay amplicon + 30 bp flank (HH1 249, HH3 210, HH4 325 bp). The amplicon joins the
published primer-binding sites with seeded random filler (GC target 0.50). Accidental diagnostic sites were removed
from the filler. Flanks are fixed windows from mRNA references (stored here as constants, no network access needed).
Usage:  python design_hh_gblocks.py --out constructs.fasta   |   python design_hh_gblocks.py --check data/gBlocks_FINAL.fasta
"""
import argparse, random, re, sys
from Bio.Seq import Seq

PRIMERS = {  # assay primers (Kumar et al. 2020), 5'->3'
    "HH1": ("ACATCTTCTTGGACGACAGCCATTTCCT", "ATGACATAGTCAGCGCTCTGCTCCCTCT"),
    "HH3": ("TTGGACATATGCTACGTACTGATT", "AACACCTTGGTATTCTTCAATCC"),
    "HH4": ("GAAGGTGTCCTCTATGCTGGT", "GGGAGGATCACCTGGAAAA"),
}
HH1_IF = "GTGAACTGGAAACTTCAGAGGTTTATCTGC"   # T-ARMS inner forward (3' base = SNP)
HH1_IR = "TCCTGCTTGGCCTGCAGCTTAGCGTA"        # T-ARMS inner reverse
FLANKS = {  # (5' flank, 3' flank), 30 bp each; HH1 from NM_001191507.1
    "HH1": ("TGTGAGAATTTCCAGGAGTTTTTATCTTTA", "AGATGCTGTTTACCATGCTTGCTTTTCTGA"),
    "HH3": ("CGGGGCTTCCCGGGCGCGATGACGGCCAGA", "AGAAATAGCACAACACAAGGAGCAAAACAA"),
    "HH4": ("GCAGGCACTGCCTGCTCTGAGAAGATTTCA", "TTGCACATATTACTGGTGGAGGATTACTGG"),
}
SEEDS = {"HH1": (101, 102), "HH3": (201,), "HH4": (301, 302, 303)}
GANTC = ("GAATC", "GATTC", "GAGTC", "GACTC")   # HinfI
IUPAC = set("ACGTRYSWKMBDHVN")

def random_seq(n, gc=0.50, seed=None):
    if n < 0 or not 0.0 <= gc <= 1.0:
        raise ValueError("n must be >= 0 and gc within [0, 1]")
    rng = random.Random(seed)
    return "".join(rng.choice("GC" if rng.random() < gc else "AT") for _ in range(n))

def purge(seq, pattern):
    """Remove every occurrence of `pattern` by changing its last base to G (repeat until none remain)."""
    while True:
        i = seq.find(pattern)
        if i < 0:
            return seq
        j = i + len(pattern) - 1
        seq = seq[:j] + ("G" if seq[j] != "G" else "A") + seq[j + 1:]

def _rc(s): return str(Seq(s).reverse_complement())

def _purge_all(s, patterns):
    for p in patterns: s = purge(s, p)
    return s

def build_hh1():
    of, orr = PRIMERS["HH1"]
    fa = _purge_all(random_seq(56, 0.5, SEEDS["HH1"][0]), GANTC)
    fb = _purge_all(random_seq(21, 0.5, SEEDS["HH1"][1]), GANTC)
    amp = lambda base: of + fa + HH1_IF[:-1] + base + _rc(HH1_IR) + fb + _rc(orr)
    return amp("C"), amp("T")

def build_hh3():
    f, r = PRIMERS["HH3"]
    rest = _purge_all(random_seq(102, 0.5, SEEDS["HH3"][0]), GANTC)
    return f + "T" + rest + _rc(r), f + "C" + rest + _rc(r)

def build_hh4():
    f, r = PRIMERS["HH4"]
    s1, s2, s3 = SEEDS["HH4"]
    fa = purge(random_seq(36, 0.5, s1), "TTAA"); fb = purge(random_seq(56, 0.5, s2), "TTAA")
    fc = random_seq(125, 0.5, s3)
    def amp(core):
        c = purge(fc[:114], "TTAA") + core + purge(fc[118:], "TTAA")
        return f + fa + "TTAA" + fb + "TTAA" + c + _rc(r)
    return amp("TTGA"), amp("TTAA")

def build_all():
    out = {}
    for g, fn in (("HH1", build_hh1), ("HH3", build_hh3), ("HH4", build_hh4)):
        wt, mut = fn(); f5, f3 = FLANKS[g]
        out[f"{g}_WT_gBlock_FINAL"] = f5 + wt + f3
        out[f"{g}_MUTANT_gBlock_FINAL"] = f5 + mut + f3
    return out

def read_fasta(path):
    d, k = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                k = line[1:].split()[0].split("|")[0]; d[k] = ""
            elif k is None:
                raise ValueError("sequence before first header")
            else:
                d[k] += line.upper()
    if not d: raise ValueError("no sequences in FASTA")
    for k, v in d.items():
        if not v or set(v) - IUPAC: raise ValueError(f"invalid or empty sequence: {k}")
    return d

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--out", help="write regenerated constructs to this FASTA")
    g.add_argument("--check", help="compare regenerated constructs with this FASTA")
    a = ap.parse_args(argv); c = build_all()
    if a.out:
        with open(a.out, "w") as fh:
            for k, v in c.items():
                fh.write(f">{k}\n" + "\n".join(v[i:i + 70] for i in range(0, len(v), 70)) + "\n")
        print(f"wrote {len(c)} constructs to {a.out}"); return 0
    ref = read_fasta(a.check); bad = [k for k, v in c.items() if ref.get(k) != v]
    print("OK: all constructs identical" if not bad else f"MISMATCH: {bad}")
    return 1 if bad else 0

if __name__ == "__main__":
    sys.exit(main())
