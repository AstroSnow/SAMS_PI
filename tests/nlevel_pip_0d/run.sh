#!/bin/bash
# 0D comparison of the collisional n-level models of SAMS and PIP (see README.md).
#   tests/nlevel_pip_0d/run.sh <PIP source dir, built (its *.o and module files)> [work dir]
# Builds the two coefficient harnesses, writes pip_colrat.txt and sams_colrat.txt, and runs relax0d.py
# (output relax0d.out; compare with relax0d_reference.out). Needs h5pfc (as PIP), g++ with C++20, NetCDF,
# python3 with numpy and scipy.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); ROOT=$(cd "$HERE/../.." && pwd)
PIP=$(cd "$1" && pwd); W=${2:-$(mktemp -d)}
mkdir -p "$W"; cd "$W" || exit 1
cp "$HERE"/pip0d.f90 "$HERE"/sams0d.cpp "$HERE"/relax0d.py .
OBJS=$(cd "$PIP" && ls *.o | grep -v '^main\.o$' | sed "s|^|$PIP/|")
h5pfc -O2 -I"$PIP" -o pip0d pip0d.f90 $OBJS
ln -sfn "$PIP"/expintcalc expintcalc
./pip0d
g++ -std=c++20 -O2 -I"$ROOT"/src/PhysicsPackages/TWOFLUID sams0d.cpp -lnetcdf -o sams0d
./sams0d "$ROOT"/data/hydrogen_atomic_rates.nc
python3 -u relax0d.py | tee relax0d.out
echo "results in $W"
