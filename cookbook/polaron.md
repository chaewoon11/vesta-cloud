# Polaron wavefunction

Input: an `.xsf` or `.cube` with |psi|^2 on a supercell grid. Such files are often too large for VESTA, and the polaron can sit
across the cell boundary, so recentre and crop first.

```
python3 scripts/prep.py crop psi2.xsf box.xsf --size 40,40,10 --power 1
python3 scripts/render.py box.xsf fig/polaron --color 128,0,255 --view top,side --trim
```

For EPW output on a hexagonal lattice, two scripts give a box whose edges are lattice vectors:

```
python3 scripts/crop_psir_xsf.py psir_plrn.xsf crop.xsf NK ncell zwin          # rhombus around the centroid
python3 scripts/psir_ortho_box_xsf.py crop.xsf box.xsf na nb ncell Z natom     # rectangle na*a x nb*sqrt(3)*a
```

| top | side |
|---|---|
| ![](examples/polaron-sns2-top.png) | ![](examples/polaron-sns2-side.png) |

- **Level:** the default is about mean + 2 sigma and depends on the box. For a level with a meaning, `prep.py info box.xsf --enclose 50`
  gives the one that encloses 50% of |psi|^2; pass it with `--iso`.
- **Box:** the crop prints how much of |psi|^2 is inside. If much is missing, make the box larger.
- **Comparing polarons:** use the same box, z window and level.
