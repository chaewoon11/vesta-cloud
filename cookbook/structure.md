# Crystal structure

Input: `.cif`, `POSCAR` / `.vasp`, `.xsf`. Convert Quantum ESPRESSO files first; the last structure in the file is taken.

```
python3 scripts/prep.py qe pw.out crystal.vasp
python3 scripts/render.py crystal.vasp fig/crystal --range 0:3,0:3,0:1 --view top,side,tilt --cell --trim
```

| top | side | tilt | `--polyhedra --reach` |
|---|---|---|---|
| ![](examples/structure-sns2-top.png) | ![](examples/structure-sns2-side.png) | ![](examples/structure-sns2-tilt.png) | ![](examples/structure-sns2-poly-tilt.png) |

- **Supercell:** `--range x0:x1,y0:y1,z0:z1` in cell units. A layer at z = 0 needs `-0.5:0.5` in z, or it is cut in two.
- **Bonds:** automatic, or by hand with `--bond A-B:max` (A). `--bond none` removes them.
- **Atoms:** `--atom El=R,G,B/radius`, colour or radius alone also work.
- **Polyhedra:** `--polyhedra --reach`. Without `--reach` atoms at the edge get none.
- **Style:** `--model fill|wire|stick`, `--perspective`, `--axes`. `--cell` draws one unit cell, not the supercell.
