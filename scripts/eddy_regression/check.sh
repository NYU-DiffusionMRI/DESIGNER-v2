#!/usr/bin/env bash
# Run the eddy cases on a commit and compare with the main baseline.
# The commit is checked out into a temporary snapshot, so you can keep editing while it runs.
#
# Usage: scripts/eddy_regression/check.sh [-c COMMIT] [CASE ...]
#   no CASE  full run: all cases
#   CASE ... quick check: only these cases (see run_case.py --list)
#   -c       commit to test (default HEAD)
set -uo pipefail
cd "$(dirname "$0")/../.."
REPO=$PWD
BASE=/apps/dayne_designer_data/eddy_baseline/d2c9adf
COMMIT=HEAD
[ "${1:-}" = "-c" ] && { COMMIT=$2; shift 2; }
SHA=$(git rev-parse --short "$COMMIT") || exit 2
OUT=/apps/dayne_designer_data/eddy_runs/$(date +%Y%m%d-%H%M%S)-$SHA
CASES=("$@")
[ ${#CASES[@]} -eq 0 ] && mapfile -t CASES < <(.venv/bin/python scripts/eddy_regression/run_case.py --list | awk '{print $1}')

# Snapshot of the commit, using this checkout's .venv; PYTHONPATH makes it import the snapshot's designer2.
git worktree add -q --detach "$OUT/src" "$SHA" || exit 2
trap 'git -C "$REPO" worktree remove --force "$OUT/src"' EXIT
ln -s "$REPO/.venv" "$OUT/src/.venv"

echo "testing $SHA -> $OUT"
PYTHONPATH="$OUT/src${PYTHONPATH:+:$PYTHONPATH}" .venv/bin/python scripts/eddy_regression/run_case.py \
    --checkout "$OUT/src" --out "$OUT" -j 4 "${CASES[@]}"
for c in "${CASES[@]}"; do
    .venv/bin/python scripts/eddy_regression/compare_runs.py "$BASE/$c" "$OUT/$c" > "$OUT/$c.compare.txt" 2>&1 \
        && echo "PASS $c" || echo "FAIL $c  ($OUT/$c.compare.txt)"
done
