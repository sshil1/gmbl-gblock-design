"""Integration: design script output must equal the released FASTA, and ab1_check must read that FASTA."""
import os, sys, subprocess
ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
import design_hh_gblocks as d, ab1_check as a

FA = os.path.join(ROOT, "data", "gBlocks_FINAL.fasta")

def test_design_equals_released_fasta():
    rel = a.read_fasta(FA)
    built = d.build_all()
    for k, v in built.items():
        assert rel[k] == v, k

def test_cli_check_passes():
    r = subprocess.run([sys.executable, os.path.join(ROOT, "src", "design_hh_gblocks.py"), "--check", FA],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr

def test_ab1_check_loads_released_fasta():
    ref = a.read_fasta(FA)
    assert {"HH1", "HH3", "HH4"} <= {k[:3] for k in ref}
