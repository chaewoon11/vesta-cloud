# vesta-cloud

A [Claude Code](https://code.claude.com/docs/en/skills) skill that draws crystal structures and 3D grid data with the real
[VESTA](https://jp-minerals.org/vesta/en/) program on a Linux machine without a screen, such as a cloud container.
It starts VESTA on a virtual display, edits VESTA's own `.vesta` settings and exports PNG images.

| structure | polaron |
|---|---|
| ![](vesta-cloud/cookbook/examples/structure-sns2-tilt.png) | ![](vesta-cloud/cookbook/examples/polaron-sns2-top.png) |
| **exciton** (electron density for a fixed hole) | **difference density** (crystal minus free atoms) |
| ![](vesta-cloud/cookbook/examples/exciton-hbn-tilt.png) | ![](vesta-cloud/cookbook/examples/density-hbn-diff-tilt.png) |

## Install

Needs Ubuntu or Debian on x86_64, Python 3, numpy and Pillow.

```
git clone https://github.com/chaewoon11/vesta-cloud
mkdir -p ~/.claude/skills && cp -r vesta-cloud/vesta-cloud ~/.claude/skills/
bash ~/.claude/skills/vesta-cloud/scripts/setup.sh      # system libraries and VESTA 3.5.8 from the official site
```

The skill is the inner `vesta-cloud/` folder. For one project only, copy it into `<project>/.claude/skills/` instead.

## Use

Ask Claude, for example "draw this POSCAR with VESTA, top and side view", or run the scripts yourself from the inner `vesta-cloud/` folder:

```
python3 scripts/render.py cookbook/examples/sns2.cif fig/sns2 --range 0:3,0:3,0:1 --view top,side,tilt --cell --trim
```

Inside `vesta-cloud/`:

- `SKILL.md`: the instructions Claude reads, and a table of common errors
- `cookbook/`: one page each for structures, polarons, excitons, Wannier functions and densities
- `cookbook/examples/run.sh`: draws the example images again
- `scripts/render.py --help`, `scripts/prep.py --help`: all options

## VESTA licence

VESTA is not included here, because its licence forbids redistribution. `setup.sh` downloads it from the official site.
Read the [VESTA licence](https://jp-minerals.org/vesta/en/download.html) before use. If you publish the images, cite
K. Momma and F. Izumi, *J. Appl. Crystallogr.* **44**, 1272 (2011).
