---
name: vesta-cloud
description: >
  Draw crystal structures and 3D grid data with the real VESTA program on a Linux machine without a
  screen, such as a Claude cloud container: unit cells and supercells, polaron and exciton wavefunctions,
  Wannier functions, electron density, difference density and colour-mapped cuts, as PNG images. Use when
  the user asks to "draw / render / plot with VESTA", has a .cif, POSCAR, .xsf, .cube, CHGCAR or .vesta
  file to turn into a figure, or says "VESTA로 그려줘", "구조 그려줘", "파동함수 그려줘", "폴라론 / 엑시톤 그림",
  "와니어 함수 그림", "전자 밀도 그려줘", "차분 밀도", "isosurface 그려줘".
---

# VESTA without a screen

`scripts/render.py` starts VESTA on a virtual display, lets it read the file, edits VESTA's own `.vesta`
settings, and has VESTA export the image. Nothing is imitated: the picture is the one desktop VESTA gives.

## Steps

1. **Install once per container** (about 15 s, Ubuntu/Debian x86_64):

   ```
   bash "<this skill dir>/scripts/setup.sh"
   ```

2. **Read the one cookbook page that fits the data**, then run its command with the user's file:

   | data | page |
   |---|---|
   | structure only: .cif, POSCAR, Quantum ESPRESSO input or output | `cookbook/structure.md` |
   | polaron \|psi\|^2 | `cookbook/polaron.md` |
   | exciton, electron density for a fixed hole | `cookbook/exciton.md` |
   | Wannier function or any signed orbital | `cookbook/wannier.md` |
   | electron density, spin density, difference of two densities, a cut plane | `cookbook/density.md` |

   `cookbook/examples/` holds a small input and the resulting image for each page; `run.sh` there draws all of them.

3. **Render small first** (`--scale 1`, 1 to 5 s per image) and look at the image. Set view, level and colours. Then do
   the final one with `--scale 4` (2184 px wide) or `--scale 8` (4368 px, up to 1 min per image).
4. **Look at the final image before you hand it over**, and report the isosurface level that `render.py` prints. A figure
   caption needs it.

`python3 scripts/render.py --help` lists all options, `python3 scripts/prep.py --help` the file preparation
(QE to POSCAR, grid statistics, cropping, markers). `render.py` needs only Python; `--trim` needs Pillow, and
`prep.py` needs numpy.

## Things to know

- **Never put VESTA in a repository.** Its licence forbids redistribution; `setup.sh` downloads it from the official site.
  It is free for academic use. Papers must cite K. Momma and F. Izumi, J. Appl. Crystallogr. 44, 1272 (2011).
- **Compare images only at the same level.** VESTA's default level is about mean + 2 sigma of the file, so it changes with
  the box and the vacuum. Pass `--iso` with a number when several images are compared.
- **A value that starts with a minus sign needs `=`**: `--range=-0.5:2.5,-0.5:2.5,0:1`.
- **A .cube is a molecule for VESTA**: atoms are not repeated by `--range`. For a crystal run `prep.py xsf` first.
- **VESTA turns the cell to its own axes**: a along x, b in the xy plane. Views are given in that frame.
- **One render at a time**: a second `render.py` waits for the first one. Give several views in one call, it is faster.
- **Large grids**: files up to about 50 MB load well. Crop or thin bigger ones with `prep.py crop`.

## When something goes wrong

| symptom | cause and fix |
|---|---|
| `VESTA not found` | run `setup.sh`, or set `VESTA_DIR` |
| `VESTA read no atoms and no grid` | the file name or format is wrong. VESTA goes by the name: `.vasp` or `POSCAR...`, `CHGCAR...`, `.xsf`, `.cube` |
| `VESTA could not read ...` | VESTA shows an error box that nobody can click: broken file, or an ending that does not fit the content |
| `another VESTA is running` | a VESTA that was started by hand from the same folder; close it |
| surface missing | the level is outside the printed grid range |
| layer cut in two at z = 0 | shift the range: `--range 0:3,0:3,-0.5:0.5` |
| driving VESTA by hand | `-nogui` writes empty images, paths must be absolute, `-save` needs the ending `.vesta`, and a `.vesta` file must name its grid without `../` |
