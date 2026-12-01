# hh_gblock_controls — design scripts and read-check for assay-surrogate reference templates

Supports the technical note on synthetic gBlock/pJET assay-surrogate reference templates for cattle
disease PCR assays (Brachyspina, CVM, HH1, HH3, HH4). Supersedes the v1.0 repository, which described an earlier design.

## Contents
- `src/design_hh_gblocks.py` — deterministic design of HH1/HH3/HH4 WT and mutant cores (30 bp flank + assay amplicon + 30 bp flank).
  Seeded `random.Random` filler, GC 0.50. Seeds: HH1 101/102, HH3 201, HH4 301/302/303. HinfI (GANTC) sites purged in HH1/HH3,
  MseI (TTAA) in HH4 (last base of the site set to G). Flanks screened for HinfI and MseI.
- `data/gBlocks_FINAL.fasta` — released designed cores: HH1 249, HH3 210, HH4 325 bp (WT/mutant), CVM 567, Brachyspina 509 bp.
- `src/ab1_check.py` — aligns Sanger `.ab1` reads (either strand) to the designs and lists substitutions/indels with Phred Q in the assay amplicon.
- `tests/` — unit tests, hardening tests, and an integration test (design output == released FASTA).

## Ordered vs deposited
Physical IDT fragments for HH1/HH3/HH4 are 350/351/350 bp: the core plus M13(-21)/pUC MCS vector arms (HH3 has one extra 5' base).
Brachyspina (509 bp) and CVM (567 bp) were ordered without arms. GenBank records deposit the designed core only.
HH4 mutant carries an engineered G>A. WT clones are wild-type/digestion controls.

## Test (Ubuntu)
    bash scripts/run_tests.sh
    python src/design_hh_gblocks.py --check data/gBlocks_FINAL.fasta
    python src/ab1_check.py data/gBlocks_FINAL.fasta /path/to/ab1_dir

## Known issues (as of the note)
- CVM mutant gBlock (IDT 112872455) was synthesised from the WT sequence (G at position 164); a corrected mutant is required.
- One-base indel (HH3 mutant, single plasmid prep) and HH1 end differences (single clone) are unresolved single-clone observations.
- Do not commit raw `.ab1` files or credentials (see `.gitignore`).

## Security notes
No `eval`/`exec`/`subprocess` in `src/`; no network access at runtime; FASTA input validated (IUPAC only, non-empty);
`.ab1` parsed by Biopython with a size cap; one malformed file is skipped and reported, never crashes the batch.
