#!/usr/bin/env python3
"""Cut a rectangular box from the rhombus that crop_psir_xsf.py writes (hexagonal lattice, a1 and a2 at 120 degrees).
Box = na*a by nb*sqrt(3)*a, centred on the |psi|^2 centroid to within half a cell, so that its edges stay lattice vectors.
|psi|^2 is interpolated bilinearly at the original spacing; atoms are kept half-open [0, L).
usage: python3 psir_ortho_box_xsf.py IN.xsf OUT.xsf na nb ncell Z [atoms per cell]        needs numpy
  ncell = size of the rhombus in unit cells, Z = atomic number of the atom the corner is snapped to
  BOX_CENTRE=exact puts the box centre exactly on the centroid (corner off the lattice)
"""
import os
import sys, numpy as np
src, dst, na, nb = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
raw = open(src).read()
h = raw[:raw.index('BEGIN_BLOCK')].split('\n')
cell = np.array([l.split() for l in h[2:5]], float)
nat = int(h[6].split()[0]); at = [l.split() for l in h[7:7 + nat]]
Z = np.array([a[0] for a in at]); xyz = np.array([a[1:4] for a in at], float)
i = raw.index('BEGIN_DATAGRID_3D'); n = [int(x) for x in raw[i:].split('\n')[1].split()]
e = raw.index('END_DATAGRID_3D')
v = np.array(raw[i:e].split('\n', 6)[6].split(), np.float32).reshape(n[::-1])   # [z, y, x], endpoints repeated
nz, ny, nx = v.shape
A = cell[:2, :2]; ncell = int(sys.argv[5])                 # rhombus = ncell x ncell primitive cells
a1, a2 = A[0] / ncell, A[1] / ncell
Lx, Ly = na * np.linalg.norm(a1), nb * np.linalg.norm(a1 + 2 * a2)
m = v.sum(0); fy, fx = np.meshgrid(np.arange(ny) / (ny - 1), np.arange(nx) / (nx - 1), indexing='ij')
xy = np.stack([fx, fy], -1) @ A; w = m / m.sum(); c = (w[..., None] * xy).sum((0, 1))
# lattice reference: an atom of species Z -> corner snapped to the lattice point nearest c - (Lx, Ly)/2
sp = sys.argv[6]
Bs = xyz[Z == sp, :2]
ref = Bs[0]; want = c - np.array([Lx, Ly]) / 2
k0 = np.round(np.linalg.solve(np.array([a1, a2]).T, want - ref))
# nearest lattice point in Cartesian distance (rounding in the oblique a1, a2 basis could leave the centroid ~a/2 off the
# box centre)
# Half steps along a1 are allowed too: the box edges are lattice vectors, so any corner keeps the box periodic. With the corner
# on a site only, a site-centred polaron cannot sit at the centre of a box with an odd nb (12 x 7: centre is a/2 off a site).
cand = [k0 + np.array([i, j]) for i in np.arange(-2, 2.01, 0.5) for j in (-2, -1, 0, 1, 2)]
k = min(cand, key=lambda kk: np.linalg.norm(ref + kk @ np.array([a1, a2]) - want)); corner = ref + k @ np.array([a1, a2])
if os.environ.get('BOX_CENTRE') == 'exact':   # box centre exactly on the |psi|^2 centroid (corner off the lattice; the box is
    corner = want                              # still periodic)
h0 = np.linalg.norm(cell[0]) / (nx - 1)
Nx, Ny = int(round(Lx / h0)), int(round(Ly / h0))
X, Y = np.meshgrid(np.arange(Nx + 1) * Lx / Nx, np.arange(Ny + 1) * Ly / Ny)
f = (np.stack([X, Y], -1) + corner) @ np.linalg.inv(A)
gx, gy = f[..., 0] * (nx - 1), f[..., 1] * (ny - 1)
assert gx.min() >= 0 and gy.min() >= 0 and gx.max() <= nx - 1 and gy.max() <= ny - 1, 'box does not fit in the rhombus'
x0 = np.minimum(np.floor(gx).astype(int), nx - 2); y0 = np.minimum(np.floor(gy).astype(int), ny - 2)
wx, wy = gx - x0, gy - y0
box = ((1 - wy) * (1 - wx) * v[:, y0, x0] + (1 - wy) * wx * v[:, y0, x0 + 1]
       + wy * (1 - wx) * v[:, y0 + 1, x0] + wy * wx * v[:, y0 + 1, x0 + 1]).astype(np.float32)
r = xyz[:, :2] - corner
tol = 1e-4
keep = (r[:, 0] >= -tol) & (r[:, 0] < Lx - tol) & (r[:, 1] >= -tol) & (r[:, 1] < Ly - tol)
r = np.maximum(r, 0.0)
sub = np.array([[Lx, 0, 0], [0, Ly, 0], [0, 0, cell[2, 2]]])
with open(dst, 'w') as o:
    o.write('CRYSTAL\nPRIMVEC\n'); [o.write('%14.7f %14.7f %14.7f\n' % tuple(q)) for q in sub]
    o.write('PRIMCOORD\n%d 1\n' % keep.sum())
    for zi, p, zz in zip(Z[keep], r[keep], xyz[keep, 2]): o.write('%3s %14.7f %14.7f %14.7f\n' % (zi, p[0], p[1], zz))
    o.write('BEGIN_BLOCK_DATAGRID_3D\npsir_plrn\nBEGIN_DATAGRID_3D_psir\n%d %d %d\n0.0 0.0 0.0\n' % (Nx + 1, Ny + 1, nz))
    [o.write('%14.7f %14.7f %14.7f\n' % tuple(q)) for q in sub]
    flat = box.ravel(); kk = flat.size // 6 * 6
    np.savetxt(o, flat[:kk].reshape(-1, 6), fmt='%.5e')
    if kk < flat.size: np.savetxt(o, flat[None, kk:], fmt='%.5e')
    o.write('END_DATAGRID_3D\nEND_BLOCK_DATAGRID_3D\n')
frac = box[:, :-1, :-1].sum() * (Lx / Nx) * (Ly / Ny) / (v[:, :-1, :-1].sum() * abs(np.linalg.det(A)) / ((nx - 1) * (ny - 1)))
print('%s: %d a x %d sqrt3 a = %.2f x %.2f A, grid %d x %d x %d, %d atoms%s, %.1f%% of |psi|^2 in the rhombus'
      % (dst.split('/')[-1], na, nb, Lx, Ly, Nx + 1, Ny + 1, nz, keep.sum(),
         ' (expected %d)' % (2 * na * nb * int(sys.argv[7])) if len(sys.argv) > 7 else '', 100 * frac))
