"""Tests for design_hh_gblocks (written first; the design script is checked against the ordered FASTA)."""
import os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import design_hh_gblocks as d

FASTA = os.path.join(os.path.dirname(__file__), "..", "data", "gBlocks_FINAL.fasta")

def test_random_seq_is_deterministic_and_acgt():
    a, b = d.random_seq(200, 0.5, 7), d.random_seq(200, 0.5, 7)
    assert a == b and set(a) <= set("ACGT") and len(a) == 200

def test_random_seq_rejects_bad_arguments():
    for bad in ((-1, 0.5), (10, -0.1), (10, 1.1)):
        try:
            d.random_seq(*bad, seed=1)
        except ValueError:
            continue
        raise AssertionError(f"accepted {bad}")

def test_purge_removes_site_and_is_idempotent():
    s = "AAGATTCAAGAATCAA"
    p = d.purge(s, "GATTC"); p = d.purge(p, "GAATC")
    assert "GATTC" not in p and "GAATC" not in p and len(p) == len(s)
    assert d.purge(p, "GATTC") == p

def test_lengths_and_snps():
    c = d.build_all()
    assert {k: len(v) for k, v in c.items()} == {
        "HH1_WT_gBlock_FINAL": 249, "HH1_MUTANT_gBlock_FINAL": 249,
        "HH3_WT_gBlock_FINAL": 210, "HH3_MUTANT_gBlock_FINAL": 210,
        "HH4_WT_gBlock_FINAL": 325, "HH4_MUTANT_gBlock_FINAL": 325}
    assert c["HH1_WT_gBlock_FINAL"][143] == "C" and c["HH1_MUTANT_gBlock_FINAL"][143] == "T"
    assert c["HH3_WT_gBlock_FINAL"][54] == "T" and c["HH3_MUTANT_gBlock_FINAL"][54] == "C"
    assert c["HH4_WT_gBlock_FINAL"][267] == "G" and c["HH4_MUTANT_gBlock_FINAL"][267] == "A"

def test_wt_and_mutant_differ_at_exactly_one_position():
    c = d.build_all()
    for g in ("HH1", "HH3", "HH4"):
        w, m = c[f"{g}_WT_gBlock_FINAL"], c[f"{g}_MUTANT_gBlock_FINAL"]
        assert sum(x != y for x, y in zip(w, m)) == 1

def test_diagnostic_site_counts():
    c = d.build_all()
    mse = lambda s: len(re.findall("(?=TTAA)", s))
    assert mse(c["HH4_MUTANT_gBlock_FINAL"]) == mse(c["HH4_WT_gBlock_FINAL"]) + 1

def test_matches_ordered_fasta_exactly():
    ref = d.read_fasta(FASTA)
    for name, seq in d.build_all().items():
        assert seq == ref[name], name

def test_assay_primers_present_in_every_construct():
    from Bio.Seq import Seq
    c = d.build_all()
    for name, seq in c.items():
        g = name[:3]
        f, r = d.PRIMERS[g]
        assert f in seq and str(Seq(r).reverse_complement()) in seq, name

def test_read_fasta_rejects_empty_and_non_acgt(tmp_path):
    p = tmp_path / "x.fa"; p.write_text("")
    try: d.read_fasta(str(p))
    except ValueError: pass
    else: raise AssertionError("empty FASTA accepted")
    p.write_text(">a\nACGTXYZ\n")
    try: d.read_fasta(str(p))
    except ValueError: pass
    else: raise AssertionError("non-IUPAC accepted")
