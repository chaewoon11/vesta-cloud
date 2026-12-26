# Example inputs

`bash run.sh [OUT_DIR]` draws all images again (about 1 min).

| file | what it is |
|---|---|
| `sns2.cif`, `sns2-pw.in` | SnS2 monolayer (relaxed cell with c cut to 6 A; start input of the relaxation) |
| `sns2-polaron.xsf.gz` | **real result**: electron polaron of monolayer SnS2, EPW, 78 x 78 fine grid, 12 x 7 box, every second grid point in the plane |
| `graphene-wannier.xsf.gz` | **made for this example**: Wannier function of the graphene pi bands, one of two per cell. PySCF, PBE, GTH potentials, gth-dzvp, 9 x 9 k points, projection onto C 2pz without spread minimisation. Not converged for research use |
| `CHGCAR-hbn.gz`, `hbn-atoms.xsf.gz` | **made for this example**: monolayer hBN valence density and the sum of free-atom densities. PySCF, PBE, GTH potentials, gth-dzvp, 3 x 3 k points, e/bohr^3. Not converged for research use |
| `hbn-exciton.cube.gz` | **made for this example**: lowest bright singlet pair of a hydrogen-ended flake B12N10H12, CIS among the pi orbitals, 6-31G, hole 0.6 A above the central N. It shows how to draw an exciton; it is not the exciton of the crystal |
