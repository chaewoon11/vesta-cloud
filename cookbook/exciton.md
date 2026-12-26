# Exciton wavefunction

Drawn is |Psi(r_e; r_h)|^2: the electron distribution while the hole is held at r_h. Mark the hole, because the picture means
nothing without its position.

Input: an `.xsf` or `.cube` from a Bethe-Salpeter code with the hole fixed, and the hole position in A in that file's coordinates.

```
python3 scripts/prep.py mark exciton.cube marked.xsf He x,y,z
python3 scripts/render.py marked.xsf fig/exciton --iso 10%:220,40,40 --atom He=0,0,0/0.35 --bond A-B:max --view top,tilt --trim
```

`He` is only a label for the marker: take any element that is not in the crystal. Set the bonds by hand, so that the marker gets none.

| top | tilt |
|---|---|
| ![](examples/exciton-hbn-top.png) | ![](examples/exciton-hbn-tilt.png) |

- **Hole position:** where the valence state has weight, not on a nodal plane. For a pi state that is slightly above the atom.
- **Large file:** crop around the hole with `prep.py crop ... --power 1 --center x,y,z`, then mark it. Cropping moves the origin to the box
  corner, so the hole is then in the middle of the box.
- **Degenerate excitons:** add |Psi|^2 of all states of the level; one state alone breaks the crystal symmetry.
