#!/usr/bin/env bash
# Usage: scripts/update_repo.sh <path-to-your-local-clone> [tag]
# Copies this package into your clone of the existing repo, runs the tests there, and commits on a new branch.
# It does NOT push. Review `git diff --stat`, then push yourself.
set -euo pipefail
SRC="$(cd "$(dirname "$0")/.." && pwd)"
DEST="${1:?path to local clone required}"; TAG="${2:-v2.0}"
[ -d "$DEST/.git" ] || { echo "not a git clone: $DEST"; exit 2; }
cd "$DEST"
git checkout -b "release-$TAG"
mkdir -p src tests data scripts
cp "$SRC"/src/*.py src/; cp "$SRC"/tests/*.py tests/; cp "$SRC"/data/gBlocks_FINAL.fasta data/
cp "$SRC"/scripts/*.sh scripts/; cp "$SRC"/README.md "$SRC"/requirements.txt "$SRC"/.gitignore .
bash scripts/run_tests.sh
git add -A && git status --short
git commit -m "Release $TAG: released design script, final gBlock FASTA, ab1_check with tests"
echo "Committed on branch release-$TAG. Next: git push -u origin release-$TAG ; git tag $TAG"
