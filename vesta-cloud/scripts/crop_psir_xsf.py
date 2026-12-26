#!/usr/bin/env python3
"""Crop an EPW psir_plrn.xsf to a small box around the polaron, for VESTA.

The full supercell file is too
heavy for VESTA, and the polaron sits on the cell corner so it shows up split
across the periodic boundary. This script recentres the grid on the |psi|^2
centroid, keeps an ncell x ncell block of unit cells (so the box is still a
lattice supercell) and a z window around the layer(s), and writes a small XSF
with atom positions only (the per-atom vector columns are dropped).

usage: python3 crop_psir_xsf.py IN.xsf OUT.xsf NK [ncell] [zwin_A]        needs numpy
  NK = nkf1 of the epw3 run (the supercell is NK x NK);
  ncell (0 or omitted = smallest box holding 99% of |psi|^2; must make ncell*grid/NK an integer);
  zwin (default 15 A) is the z window centred on the layer(s). Use the same window for images that are compared:
  VESTA's default level (mean + 2 sigma) depends on it.
"""
import os
import sys

import numpy as np


def read_xsf(path):
    with open(path, 'rb') as f:
        raw = f.read()
    j = raw.index(b'BEGIN_DATAGRID_3D')
    head = raw[:j].decode().split('\n')
    i = head.index('PRIMVEC')
    cell = np.array([l.split() for l in head[i + 1:i + 4]], float)
    i = head.index('PRIMCOORD')
    nat = int(head[i + 1].split()[0])
    at = np.array([l.split()[:4] for l in head[i + 2:i + 2 + nat]], float)
    s = j
    for _ in range(6):                  # skip BEGIN line, dims, origin, 3 span vectors
        s = raw.index(b'\n', s) + 1
    n = [int(x) for x in raw[raw.index(b'\n', j) + 1:].split(b'\n', 1)[0].split()]
    e = raw.find(b'END_DATAGRID_3D', s)
    if e < 0:
        sys.exit('%s: no END_DATAGRID_3D, file is truncated' % path)
    rho = np.array(raw[s:e].split(), dtype=np.float32)
    del raw
    return cell, at[:, 0].astype(int), at[:, 1:], rho.reshape(n[::-1])  # [z, y, x]


def write_xsf(path, cell, z, xyz, rho):
    nz, ny, nx = rho.shape
    with open(path, 'w') as f:
        f.write('CRYSTAL\nPRIMVEC\n')
        for v in cell:
            f.write('%14.7f %14.7f %14.7f\n' % tuple(v))
        f.write('PRIMCOORD\n%d 1\n' % len(z))
        for zi, r in zip(z, xyz):
            f.write('%3d %14.7f %14.7f %14.7f\n' % (zi, *r))
        f.write('BEGIN_BLOCK_DATAGRID_3D\npsir_plrn\nBEGIN_DATAGRID_3D_psir\n')
        f.write('%d %d %d\n0.0 0.0 0.0\n' % (nx, ny, nz))
        for v in cell:
            f.write('%14.7f %14.7f %14.7f\n' % tuple(v))
        v = rho.ravel()
        n6 = v.size // 6 * 6
        np.savetxt(f, v[:n6].reshape(-1, 6), fmt='%.5e')
        if n6 < v.size:
            np.savetxt(f, v[None, n6:], fmt='%.5e')
        f.write('END_DATAGRID_3D\nEND_BLOCK_DATAGRID_3D\n')


def periodic_centroid(m):
    """Grid index (iy, ix) of the centre of mass of a periodic 2D map. The maximum alone
    can sit on a side lobe when several sites are equally bright."""
    c = []
    for w, n in ((m.sum(1), m.shape[0]), (m.sum(0), m.shape[1])):
        ph = np.angle((w * np.exp(2j * np.pi * np.arange(n) / n)).sum()) / (2 * np.pi)
        c.append(int(round(ph % 1.0 * n)) % n)
    return tuple(c)


def auto_ncell(m, iy, ix, nk, target=0.99):
    """Smallest ncell (box commensurate with the grid) holding target of the in-plane |psi|^2."""
    ny, nx = m.shape
    m = np.roll(m, (ny // 2 - iy, nx // 2 - ix), (0, 1))
    for ncell in range(2, nk + 1):
        if (ncell * nx) % nk or (ncell * ny) % nk:
            continue
        na, nb = ncell * nx // nk, ncell * ny // nk
        box = m[ny // 2 - nb // 2:ny // 2 - nb // 2 + nb, nx // 2 - na // 2:nx // 2 - na // 2 + na]
        if box.sum() >= target * m.sum():
            return ncell
    return nk


def main(src, out, nk, ncell=0, zwin=15.0):
    cell, z, xyz, rho = read_xsf(src)
    nz, ny, nx = rho.shape
    m = rho.sum(0)
    iy, ix = periodic_centroid(m)
    if not ncell:
        ncell = auto_ncell(m, iy, ix, nk)
    if (ncell * nx) % nk or (ncell * ny) % nk:
        sys.exit('ncell * grid / nkf must be an integer (grid %d, nkf %d)' % (nx, nk))
    na, nb = ncell * nx // nk, ncell * ny // nk
    nc = int(round(zwin / cell[2, 2] * nz))

    # box start: in-plane centred on the |psi|^2 centroid, z centred on the layer(s)
    fz = (xyz @ np.linalg.inv(cell))[:, 2]
    fz_mid = np.angle(np.exp(2j * np.pi * fz).mean()) / (2 * np.pi)
    s = np.array([ix - na // 2, iy - nb // 2, int(round(fz_mid * nz)) - nc // 2])

    # grid points s .. s+n inclusive (XSF general grid repeats the end point)
    idx = [np.arange(s[0], s[0] + na + 1) % nx, np.arange(s[1], s[1] + nb + 1) % ny,
           np.arange(s[2], s[2] + nc + 1) % nz]
    box = rho[np.ix_(idx[2], idx[1], idx[0])]

    # atoms: fractional coords relative to the box origin, wrapped, kept inside the box
    f = (xyz @ np.linalg.inv(cell) - s / np.array([nx, ny, nz])) % 1.0
    f[f > 1 - 1e-6] -= 1.0
    lim = np.array([na / nx, nb / ny, nc / nz])
    keep = np.all((f >= -1e-6) & (f < lim - 1e-6), axis=1)
    sub = cell * (lim[:, None])
    xyz_box = (f[keep] / lim) @ sub

    write_xsf(out, sub, z[keep], xyz_box, box)
    frac = box[:-1, :-1, :-1].sum() / rho.sum()
    print('%s: box %d x %d cells x %.1f A, grid %s, %d atoms, %.1f%% of |psi|^2 -> %s (%.1f MB)'
          % (src, ncell, ncell, nc * cell[2, 2] / nz, box.shape[::-1], keep.sum(),
             100 * frac, out, os.path.getsize(out) / 1e6))


if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) < 3:
        sys.exit(__doc__)
    main(a[0], a[1], int(a[2]), *([int(a[3])] if len(a) > 3 else []), *([float(a[4])] if len(a) > 4 else []))
