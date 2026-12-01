import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import pytest
import ab1_check as a

REF = "ACGTACGTTTGGAATCGATCGGATCGATTACGGATC"

def run(read, ref=REF):
    return a.align_read(ref, read, [40] * len(read), a.make_aligner())

def test_identity():
    assert run(REF)[1] == []

def test_snp():
    d = run(REF[:10] + "A" + REF[11:])[1]
    assert d and d[0][0] == "SUB" and d[0][1] == 11

def test_deletion_in_homopolymer():
    assert any(x[0] == "DEL" for x in run(REF[:12] + REF[13:])[1])

def test_insertion():
    assert any(x[0] == "INS" for x in run(REF[:15] + "T" + REF[15:])[1])

def test_length_mismatch_rejected():
    with pytest.raises(ValueError):
        a.align_read(REF, REF, [40], a.make_aligner())

def test_detect_gene():
    assert a.detect_gene("E04_HH4 WT FOR") == "HH4"
    for bad in ("A01_unknown", "A01_HH1_HH3"):
        with pytest.raises(ValueError): a.detect_gene(bad)

def test_reverse_strand_is_resolved():
    from Bio.Seq import Seq
    ref = {"HH1_WT": "TTGACCATGGCATTCAGGACTTAGCAATCGGATAGCCAT" * 3}
    seq = str(Seq(ref["HH1_WT"][10:90]).reverse_complement())
    s, k, d, rs, qs, strand = a.best_alignment(ref, "HH1", seq, [40] * len(seq), a.make_aligner())
    assert strand == "-" and d == []

def test_fasta_validation(tmp_path):
    p = tmp_path / "b.fa"; p.write_text(">x\nAC!GT\n")
    with pytest.raises(ValueError): a.read_fasta(str(p))
    p.write_text("ACGT\n")
    with pytest.raises(ValueError): a.read_fasta(str(p))

def test_garbage_ab1_does_not_crash_batch(tmp_path, capsys):
    ref = tmp_path / "r.fa"; ref.write_text(">HH1_WT\nACGTACGTACGT\n")
    rd = tmp_path / "reads"; rd.mkdir()
    (rd / "A01-HH1.ab1").write_bytes(b"not an ab1 file")
    assert a.main([str(ref), str(rd)]) == 1
    assert "SKIPPED" in capsys.readouterr().out

def test_main_rejects_missing_dir(tmp_path):
    assert a.main([str(tmp_path / "r.fa"), str(tmp_path / "nope")]) == 2
