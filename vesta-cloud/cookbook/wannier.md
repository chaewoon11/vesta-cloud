# Wannier function

Input: a signed function as `.xsf` or `.cube`. Positive and negative lobes get two colours.

```
python3 scripts/prep.py crop wannier.cube wann.xsf --size 10,10,10 --open --stride 2      # only if the file is large
python3 scripts/render.py wann.xsf fig/wannier --signed 10%:255,210,0:0,190,230 --view top,side --trim
```

`--size` is in A along the cell vectors, `--stride 2` keeps every second point, `--open` is for a grid that does not repeat.

| top | side |
|---|---|
| ![](examples/wannier-graphene-top.png) | ![](examples/wannier-graphene-side.png) |

The images show a pi-band Wannier function of graphene at 5%, where the opposite-sign tails on the neighbours appear.

- **Level:** `10%` is 10% of the largest |value|; 5% to 20% is a good start. For several functions in one figure use one absolute level.
- **Sign:** the overall sign is arbitrary, so equivalent functions can come out with the colours exchanged.
- **Box:** the crop prints how much of |w|^2 is inside. If much is missing, make the box or the Wannier plot supercell larger.
