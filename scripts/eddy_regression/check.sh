#!/usr/bin/env bash
# Run the eddy cases on a commit and compare with the main baseline.
# Only designer2 comes from COMMIT (checked out into a temporary snapshot), so you can keep
# editing designer2 while it runs. The harness (scripts/eddy_regression/*) runs from this
# working tree: uncommitted edits to it take effect, so don't edit it during a run.
#
# Usage: scripts/eddy_regression/check.sh [-b] [-c COMMIT] [-j JOBS] [CASE ...]
#   no CASE  full run: all cases
#   CASE ... quick check: only these cases (see run_case.py --list)
#   -c       commit to test (default HEAD)
#   -j       cases to run in parallel (default 4)
#   -b       build the baseline instead (into $BASE, no comparison), e.g. -b -c main
set -uo pipefail
cd "$(dirname "$0")/../.."
REPO=$PWD
BASE=${BASE:-$REPO/data/eddy_baseline/d2c9adf}  # override to build extra cases elsewhere
COMMIT=HEAD
BUILD=0
JOBS=4
while getopts "bc:j:" opt; do
    case $opt in
        b) BUILD=1 ;;
        c) COMMIT=$OPTARG ;;
        j) JOBS=$OPTARG ;;
        *) exit 2 ;;
    esac
done
shift $((OPTIND - 1))
[[ $JOBS =~ ^[1-9][0-9]*$ ]] || { echo "-j: expected a positive integer, got '$JOBS'"; exit 2; }
SHA=$(git rev-parse --short "$COMMIT") || exit 2
if [ $BUILD = 1 ]; then
    OUT=$BASE
    [ -e "$OUT" ] && { echo "$OUT exists: remove it first"; exit 2; }
else
    OUT=$REPO/data/eddy_runs/$(date +%Y%m%d-%H%M%S)-$SHA
fi
CASES=("$@")
[ ${#CASES[@]} -eq 0 ] && mapfile -t CASES < <(.venv/bin/python scripts/eddy_regression/run_case.py --list | awk '{print $1}')

# Snapshot of the commit, using this checkout's .venv; PYTHONPATH makes it import the snapshot's designer2.
# The baseline is built the same way, so both sides have the same directory layout.
git worktree add -q --detach "$OUT/checkout" "$SHA" || exit 2
trap 'git -C "$REPO" worktree remove --force "$OUT/checkout"' EXIT
ln -s "$REPO/.venv" "$OUT/checkout/.venv"

# designer2 is in src/ since the src-layout move; older commits have it at the repo root.
PKG_ROOT=$OUT/checkout
[ -d "$OUT/checkout/src/designer2" ] && PKG_ROOT=$OUT/checkout/src
# The snapshot has no built C++ extension: use this checkout's (built by `uv sync`).
RPG=("$REPO"/src/designer2/rpg.*.so)
[ -e "${RPG[0]}" ] || { echo "designer2.rpg is not built: run uv sync"; exit 2; }
ln -s "${RPG[@]}" "$PKG_ROOT/designer2/"

echo "testing $SHA -> $OUT"
PYTHONPATH="$PKG_ROOT${PYTHONPATH:+:$PYTHONPATH}" .venv/bin/python scripts/eddy_regression/run_case.py \
    --checkout "$OUT/checkout" --out "$OUT" -j "$JOBS" "${CASES[@]}"
[ $BUILD = 1 ] && exit 0
for c in "${CASES[@]}"; do
    .venv/bin/python scripts/eddy_regression/compare_runs.py "$BASE/$c" "$OUT/$c" > "$OUT/$c.compare.txt" 2>&1 \
        && echo "PASS $c" || echo "FAIL $c  ($OUT/$c.compare.txt)"
done
