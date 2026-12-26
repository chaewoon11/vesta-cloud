#!/usr/bin/env bash
# Draw every example again. usage: bash run.sh [OUT_DIR]      needs setup.sh done, and python3 with numpy and Pillow
set -euo pipefail
out=$(realpath -m "${1:-.}"); cd "$(dirname "$0")"; mkdir -p "$out"
PY=${PYTHON:-python3}; tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
render() { "$PY" ../../scripts/render.py "$@"; }
prep() { "$PY" ../../scripts/prep.py "$@"; }

# structure.md
render sns2.cif "$out/structure-sns2" --range 0:3,0:3,0:1 --view top,side,tilt --cell --trim
render sns2.cif "$out/structure-sns2-poly" --range=-0.1:2.1,-0.1:2.1,0:1 --view tilt --polyhedra --reach --trim
prep qe sns2-pw.in "$tmp/sns2.vasp"
render "$tmp/sns2.vasp" "$out/structure-sns2-qe" --range 0:3,0:3,-0.5:0.5 --view side --trim
# polaron.md
render sns2-polaron.xsf.gz "$out/polaron-sns2" --color 128,0,255 --view top,side --trim
# exciton.md
prep mark hbn-exciton.cube.gz "$tmp/exciton.xsf" He 0,0,0.6
render "$tmp/exciton.xsf" "$out/exciton-hbn" --iso 10%:220,40,40 --atom He=0,0,0/0.35 \
    --bond B-N:1.7 --bond B-H:1.3 --bond N-H:1.2 --view top,tilt --trim
# wannier.md
render graphene-wannier.xsf.gz "$out/wannier-graphene" --signed 5%:255,210,0:0,190,230 --range 0:0.99,0:0.99,0:1 --view top,side --trim
# density.md
render CHGCAR-hbn.gz "$out/density-hbn" --iso 0.2:255,255,0 --range 0:3,0:3,0:1 --view tilt --trim
render CHGCAR-hbn.gz "$out/density-hbn-plane" --no-iso --plane 0,0,1,5 --plane-range 0:0.3 --range 0:3,0:3,0:1 --trim
render CHGCAR-hbn.gz "$out/density-hbn-diff" --subtract hbn-atoms.xsf.gz --signed 15% --range=-0.5:2.5,-0.5:2.5,0:1 --view top,tilt --trim
