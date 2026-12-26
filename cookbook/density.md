# Electron density, difference density, cut plane

Input: `CHGCAR`, `.xsf` or `.cube`. Turn a `.cube` of a crystal into a periodic `.xsf` first: `prep.py xsf rho.cube rho.xsf`.

```
# density
python3 scripts/render.py CHGCAR fig/rho --iso 0.2:255,255,0 --range 0:3,0:3,0:1 --view tilt --trim
# cut plane h,k,l at distance d (A) from the origin
python3 scripts/render.py CHGCAR fig/cut --no-iso --plane 0,0,1,5 --plane-range 0:0.3 --range 0:3,0:3,0:1 --trim
# difference: first file minus the --subtract files, gain and loss in two colours
python3 scripts/render.py CHGCAR_AB fig/diff --subtract CHGCAR_A --subtract CHGCAR_B --signed 15% --view top,tilt --trim
```

| density | cut | difference, top | difference, tilt |
|---|---|---|---|
| ![](examples/density-hbn-tilt.png) | ![](examples/density-hbn-plane-top.png) | ![](examples/density-hbn-diff-top.png) | ![](examples/density-hbn-diff-tilt.png) |

- **Units:** VESTA holds a CHGCAR in e/bohr^3; `.cube` and `.xsf` values are taken as written.
- **Difference:** all files need the same cell, grid and potentials.
- **Colour map:** blue to green to red. Give the range in the caption.
- **Cut edges:** surfaces are left open at the edge of the range; `--caps` fills them with the colour map.
