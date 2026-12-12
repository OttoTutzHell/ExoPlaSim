#!/usr/bin/env bash
# Build the four worktrees of the equivalence test into DIR (default: ./eqtrees).
#   A  old code, old flags   (the reference)
#   D  old code, new flags   (rounding-only perturbation: the noise floor)
#   C  new code, old flags   (isolates the code rewrite; also keeps -fcheck=all bounds checking)
#   B  new code, new flags   (what production runs use)
# OLD/NEW default to the commits either side of the performance work (Nov 2026).
# Needs: gfortran, mpif90, python3 with numpy scipy netCDF4 matplotlib meson ninja.
set -euo pipefail
DIR=${1:-eqtrees}; OLD=${OLD:-4b465fb}; NEW=${NEW:-HEAD}
mkdir -p "$DIR"
git worktree add --detach "$DIR/A" "$OLD"; git worktree add --detach "$DIR/D" "$OLD"
git worktree add --detach "$DIR/C" "$NEW"; git worktree add --detach "$DIR/B" "$NEW"
python3 - "$DIR" <<'EOF'
import sys
S = sys.argv[1]
old = '-O3 -cpp -fcheck=all -ffixed-line-length-132 -ffpe-trap=invalid,zero,overflow -ffpe-summary=none'
new = '-O3 -march=native -funroll-loops -cpp -ffixed-line-length-132 -ffpe-trap=invalid,zero,overflow -ffpe-summary=none'
for d, a, b in [("C", new, old), ("D", old, new)]:
    p = f"{S}/{d}/exoplasim/configure.sh"; t = open(p).read()
    assert t.count(a) == 1, f"{d}: expected one gfortran>=4.9 flag line to swap, found {t.count(a)}"
    open(p, "w").write(t.replace(a, b))
EOF
echo "trees ready in $DIR; run e.g.: python3 run_one.py $DIR/A A_s48 48"
