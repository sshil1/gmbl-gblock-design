#!/usr/bin/env bash
# Ubuntu: create venv, install deps, run unit + integration tests, verify design reproduces the released FASTA.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 -m venv .venv
. .venv/bin/activate
pip install -q -r requirements.txt
pytest -q
python src/design_hh_gblocks.py --check data/gBlocks_FINAL.fasta
echo "ALL CHECKS PASSED"
