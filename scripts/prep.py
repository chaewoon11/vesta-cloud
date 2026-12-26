#!/usr/bin/env python3
"""Prepare input files for render.py. Needs numpy (qe does not). Reads .xsf and .cube, also gzipped; writes .xsf (A).

prep.py qe   IN OUT.vasp                    Quantum ESPRESSO pw.x input or output -> POSCAR (last structure in the file)
prep.py info IN [--enclose 50,80]           grid, atoms, range, mean + 2 sigma, and the levels whose surface encloses that
                                            many percent of the integral of |f|
prep.py xsf  IN OUT.xsf                     same grid and atoms as a periodic .xsf, e.g. for a .cube of a crystal
prep.py crop IN OUT.xsf --size A,B,C        cut a box of A x B x C (A, along the cell vectors) around the centre of the function
        [--power 2] [--center x,y,z] [--stride n[,n,n]] [--open]
                                            centre = centroid of |f|^power (use 1 if the file already holds |psi|^2).
                                            The grid is taken as periodic; --open for a grid that is not (molecule, Wannier cube)
                                            --stride keeps every n-th point, for a smaller file
prep.py mark IN OUT.xsf EL x,y,z            add an atom of element EL at x,y,z (A), e.g. a marker at the fixed hole of an exciton
"""
import argparse, gzip, math, re, sys

BOHR = 0.529177210903
EL = ('X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh '
      'Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn '
      'Fr Ra Ac Th Pa U').split()


def text_of(path):
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as f:
        return f.read()


# ---------- Quantum ESPRESSO ----------
def qe(src, dst):
    t = text_of(src)
    num = r'[-+]?\d*\.?\d+(?:[eEdD][-+]?\d+)?'
    fl = lambda s: float(s.replace('d', 'e').replace('D', 'e'))
    rows = lambda s: [[fl(x) for x in re.findall(num, l)[:3]] for l in s.strip().splitlines()]
    out = 'Program PWSCF' in t
    cards = list(re.finditer(r'(?mi)^\s*CELL_PARAMETERS[ \t]*[({]?\s*(\w*)(?:\s*=\s*(%s))?.*\n((?:\s*%s\s+%s\s+%s.*\n){3})' % ((num,) * 4), t))
    alat = None
    if out:
        m = re.search(r'lattice parameter \(alat\)\s*=\s*(%s)' % num, t)
        alat = fl(m.group(1)) * BOHR
    else:
        m = re.search(r'(?i)celldm\(1\)\s*=\s*(%s)' % num, t); n = re.search(r'(?i)(?<![\w])A\s*=\s*(%s)' % num, t)
        alat = fl(m.group(1)) * BOHR if m else fl(n.group(1)) if n else None
    if cards:
        unit, val, body = cards[-1].groups()
        k = {'angstrom': 1.0, 'bohr': BOHR}.get(unit.lower()) or (fl(val) * BOHR if val else alat)
        if not k:
            sys.exit('CELL_PARAMETERS in alat, but the file gives no alat')
        cell = [[k * x for x in r] for r in rows(body)]
    elif out:
        cell = [[alat * fl(x) for x in r] for r in re.findall(r'a\(\d\) = \(\s*(%s)\s+(%s)\s+(%s)' % ((num,) * 3), t)[-3:]]
    else:
        ib = re.search(r'(?i)ibrav\s*=\s*(-?\d+)', t); ib = int(ib.group(1)) if ib else 0
        m = re.search(r'(?i)celldm\(3\)\s*=\s*(%s)' % num, t); n = re.search(r'(?i)(?<![\w])C\s*=\s*(%s)' % num, t)
        c = fl(m.group(1)) * alat if m else fl(n.group(1)) if n else None
        a = alat
        cell = {1: [[a, 0, 0], [0, a, 0], [0, 0, a]], 2: [[-a/2, 0, a/2], [0, a/2, a/2], [-a/2, a/2, 0]],
                4: c and [[a, 0, 0], [-a/2, a*math.sqrt(3)/2, 0], [0, 0, c]], 6: c and [[a, 0, 0], [0, a, 0], [0, 0, c]]}.get(ib)
        if not cell:
            sys.exit('ibrav = %d input is not supported here: give the pw.x output instead' % ib)
    pos = list(re.finditer(r'(?mi)^\s*ATOMIC_POSITIONS[ \t]*[({]?\s*(\w*).*\n((?:\s*[A-Z][a-z]?\w*\s+%s\s+%s\s+%s.*\n?)+)' % ((num,) * 3), t))
    if pos:
        unit, body = pos[-1].groups(); unit = unit.lower() or 'alat'
        at = [(l.split()[0], [fl(x) for x in l.split()[1:4]]) for l in body.strip().splitlines()]
    elif out:                                            # scf output: 'site n. atom positions (alat units)'
        unit, at = 'alat', []
        for l in re.findall(r'(?m)^\s+\d+\s+(\w+)\s+tau\(\s*\d+\) = \(\s*(%s)\s+(%s)\s+(%s)' % ((num,) * 3), t):
            at.append((l[0], [fl(x) for x in l[1:]]))
    else:
        sys.exit('no ATOMIC_POSITIONS in ' + src)
    k = {'crystal': None, 'angstrom': 1.0, 'bohr': BOHR, 'alat': alat}[unit]
    sym = [re.match(r'[A-Z][a-z]?', a).group(0) for a, _ in at]
    sym = [s if s in EL else s[0] for s in sym]
    kinds = list(dict.fromkeys(sym))
    with open(dst, 'w') as f:
        f.write('from %s\n1.0\n' % src.split('/')[-1])
        for r in cell:
            f.write('%16.9f %16.9f %16.9f\n' % tuple(r))
        f.write(' '.join(kinds) + '\n' + ' '.join(str(sym.count(s)) for s in kinds) + '\n')
        f.write('Direct\n' if k is None else 'Cartesian\n')
        for s in kinds:
            for q, (_, r) in zip(sym, at):
                if q == s:
                    f.write('%16.9f %16.9f %16.9f\n' % tuple(x * (k or 1.0) for x in r))
    print('%s: %d atoms (%s) -> %s' % (src, len(at), ' '.join('%s%d' % (s, sym.count(s)) for s in kinds), dst))


# ---------- grids ----------
class Grid:
    """f[ix, iy, iz] on origin + ix*step[0] + iy*step[1] + iz*step[2] (A), atoms Z and xyz (A).
    wrap = True: the end points are not stored and the grid repeats after n*step."""
    def __init__(self, f, origin, step, Z, xyz, wrap):
        self.f, self.origin, self.step, self.Z, self.xyz, self.wrap = f, origin, step, Z, xyz, wrap


def read(path):
    import numpy as np
    t = text_of(path)
    if re.search(r'\.cube(\.gz)?$', path):
        h = t.split('\n', 6)
        nat, *o = h[2].split()[:4]
        ax = [l.split() for l in h[3:6]]
        nat, orb = abs(int(nat)), int(nat) < 0
        body = h[6].split('\n', nat + orb)
        at = np.array([l.split() for l in body[:nat]], float).reshape(-1, 5)
        n = [int(a[0]) for a in ax]
        k = BOHR if n[0] > 0 else 1.0
        n = [abs(i) for i in n]
        f = np.array(body[-1].split(), float).reshape(n)
        return Grid(f, np.array(o, float) * k, np.array([a[1:4] for a in ax], float) * k, at[:, 0].astype(int), at[:, 2:] * k, True)
    m = re.search(r'BEGIN_DATAGRID_3D.*\n', t)
    l = t[:m.start()].split('\n')
    key = [x.strip() for x in l]
    if 'PRIMCOORD' in key:
        i = key.index('PRIMCOORD'); nat = int(l[i + 1].split()[0]); rows = l[i + 2:i + 2 + nat]
    else:
        i = key.index('ATOMS'); rows = [x for x in l[i + 1:] if re.match(r'\s*\w+\s+[-\d.]', x)]
    at = [r.split()[:4] for r in rows]
    Z = np.array([int(a[0]) if a[0].isdigit() else EL.index(a[0]) for a in at])
    h = t[m.end():].split('\n', 5)
    n = [int(x) for x in h[0].split()]
    span = np.array([x.split() for x in h[2:5]], float)
    f = np.array(h[5][:h[5].index('END_DATAGRID')].split(), float).reshape(n[::-1]).transpose(2, 1, 0)
    step = span / (np.array(n)[:, None] - 1)
    return Grid(f[:-1, :-1, :-1], np.array(h[1].split(), float), step, Z, np.array([a[1:] for a in at], float), True)


def write(path, g):
    """XSF with the box as the cell. The last plane repeats the first one if g.wrap, otherwise it is already in f."""
    import numpy as np
    f = np.pad(g.f, [(0, 1)] * 3, mode='wrap') if g.wrap else g.f
    n = f.shape
    cell = g.step * (np.array(n)[:, None] - 1)
    row = lambda r: '%14.7f %14.7f %14.7f\n' % tuple(r)
    with open(path, 'w') as o:
        o.write('CRYSTAL\nPRIMVEC\n' + ''.join(map(row, cell)) + 'PRIMCOORD\n%d 1\n' % len(g.Z))
        for z, r in zip(g.Z, g.xyz - g.origin):
            o.write('%3d ' % z + row(r))
        o.write('BEGIN_BLOCK_DATAGRID_3D\ngrid\nBEGIN_DATAGRID_3D_grid\n%d %d %d\n0.0 0.0 0.0\n' % n + ''.join(map(row, cell)))
        v = f.transpose(2, 1, 0).ravel()
        for i in range(0, v.size, 6):
            o.write(' '.join('%.5e' % x for x in v[i:i + 6]) + '\n')
        o.write('END_DATAGRID_3D\nEND_BLOCK_DATAGRID_3D\n')
    print('%s: %.2f x %.2f x %.2f A, grid %d x %d x %d, %d atoms' % (path, *np.linalg.norm(cell, axis=1), *n, len(g.Z)))


def info(g, enclose):
    import numpy as np
    n = g.f.shape
    print('grid %d x %d x %d, box %.3f x %.3f x %.3f A, %d atoms' % (*n, *np.linalg.norm(g.step * np.array(n)[:, None], axis=1), len(g.Z)))
    dv = abs(np.linalg.det(g.step))
    print('range %.6g to %.6g, mean + 2 sigma %.6g, integral %.6g (value x A^3)'
          % (g.f.min(), g.f.max(), g.f.mean() + 2 * g.f.std(), g.f.sum() * dv))
    a = np.sort(np.abs(g.f).ravel())[::-1]
    c = np.cumsum(a) / a.sum()
    for p in enclose:
        print('level %.6g encloses %g%% of the integral of |f|' % (a[np.searchsorted(c, p / 100)], p))


def crop(g, size, power, center, stride, periodic):
    import numpy as np
    n = np.array(g.f.shape)
    w = np.abs(g.f) ** power
    if center is None:
        i0 = []
        for ax in range(3):
            m = w.sum(tuple(k for k in range(3) if k != ax)); i = np.arange(n[ax])
            if periodic:
                i0.append(np.angle((m * np.exp(2j * np.pi * i / n[ax])).sum()) / (2 * np.pi) % 1.0 * n[ax])
            else:
                i0.append((m * i).sum() / m.sum())
        i0 = np.array(i0)
        print('centre at %.3f %.3f %.3f A' % tuple(g.origin + i0 @ g.step))
    else:
        i0 = (np.array(center) - g.origin) @ np.linalg.inv(g.step)
    k = np.maximum(np.round(np.array(size) / np.linalg.norm(g.step, axis=1) / stride).astype(int), 1) * stride     # steps in the box
    if periodic:
        k = np.minimum(k, n // stride * stride)
    s = np.round(i0 - k / 2).astype(int)
    if periodic:
        idx = [np.arange(s[a], s[a] + k[a] + 1, stride[a]) % n[a] for a in range(3)]
    else:
        s = np.maximum(s, 0); k = np.minimum(k, (n - 1 - s) // stride * stride)
        idx = [np.arange(s[a], s[a] + k[a] + 1, stride[a]) for a in range(3)]
    f = g.f[np.ix_(*idx)]
    corner = g.origin + s @ g.step
    q = (g.xyz - corner) @ np.linalg.inv(g.step)             # atoms in grid steps from the corner
    if periodic:
        q = (q + 1e-4) % n - 1e-4
    keep = np.all((q > -1e-3) & (q < k - 1e-3), axis=1)
    inside = [np.arange(s[a], s[a] + k[a] + (not periodic)) % n[a] for a in range(3)]
    print('%.1f%% of |f|^%g is in the box' % (100 * w[np.ix_(*inside)].sum() / w.sum(), power))
    return Grid(f, np.zeros(3), g.step * stride[:, None], g.Z[keep], q[keep] @ g.step, False)


def main():
    if len(sys.argv) < 2 or set(sys.argv) & {'-h', '--help'}:
        return print(__doc__)
    p = argparse.ArgumentParser(usage=__doc__.replace('%', '%%'))
    s = p.add_subparsers(dest='cmd', required=True)
    a = s.add_parser('qe'); a.add_argument('src'); a.add_argument('dst')
    a = s.add_parser('xsf'); a.add_argument('src'); a.add_argument('dst')
    a = s.add_parser('info'); a.add_argument('src'); a.add_argument('--enclose', default='50,80')
    a = s.add_parser('crop'); a.add_argument('src'); a.add_argument('dst'); a.add_argument('--size', required=True)
    a.add_argument('--power', type=float, default=2); a.add_argument('--center'); a.add_argument('--stride', default='1')
    a.add_argument('--open', action='store_true')
    a = s.add_parser('mark'); a.add_argument('src'); a.add_argument('dst'); a.add_argument('el'); a.add_argument('xyz')
    # argparse takes a value such as -1.2,0,0 for an option: allow it for mark
    o = p.parse_args([' ' + v if re.match(r'-[\d.]', v) else v for v in sys.argv[1:]])
    if o.cmd == 'qe':
        return qe(o.src, o.dst)
    import numpy as np
    vec = lambda t: [float(v) for v in t.split(',')]
    g = read(o.src)
    if o.cmd == 'info':
        return info(g, vec(o.enclose))
    if o.cmd == 'crop':
        st = [int(v) for v in o.stride.split(',')]
        g = crop(g, vec(o.size), o.power, vec(o.center) if o.center else None, np.array(st * 3 if len(st) == 1 else st), not o.open)
    if o.cmd == 'mark':
        g.Z = np.append(g.Z, EL.index(o.el)); g.xyz = np.vstack([g.xyz, vec(o.xyz)])
    write(o.dst, g)


if __name__ == '__main__':
    main()
