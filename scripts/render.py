#!/usr/bin/env python3
"""Render a structure or a 3D grid file with the real VESTA program on a machine without a screen.

usage: render.py INPUT OUT_STEM [options]      writes OUT_STEM-<view>.png for every view
  INPUT   anything VESTA opens: .cif, POSCAR/.vasp, .xsf, .cube, CHGCAR, .vesta, also with .gz  (Quantum ESPRESSO files: prep.py qe first)

views and size
  --view NAMES      comma list: top (default; a right, looking down c), side (a right, c up), side2 (90 deg about c from side,
                    c up), tilt (oblique, c up). Or rx/ry/rz = rotations in degrees applied to top, x first, e.g. --view=-70/0/20
  --zoom X          1 = VESTA fits the object (default 1)
  --scale N         pixels: N x the window, default 4
  --trim            cut the white margin (needs Pillow)
  --perspective     default is parallel projection
atoms
  --range R         drawn range in cell units, x0:x1,y0:y1,z0:z1, e.g. 0:3,0:3,0:1
  --atom SPEC       El=R,G,B or El=R,G,B/radius or El=/radius; repeatable
  --bond SPEC       A-B:max or A-B:min:max (A); repeatable; replaces VESTA's automatic bonds. --bond none removes them
  --reach           also draw atoms outside the range that are bonded to atoms inside (VESTA default; off here)
  --polyhedra       draw coordination polyhedra around the first atom of each bond
  --model NAME      ball (default), fill, poly, wire, stick
  --no-atoms        grid only
  --cell / --axes   draw the cell edges / the axis arrows (off by default)
grid data
  --iso SPEC        LEVEL[:R,G,B[:opacity 0-255]]; repeatable; replaces the default surface. LEVEL is in the unit VESTA holds
                    (see the printed range), or 'NN%' of the largest |value|. A negative LEVEL draws the negative lobe
  --signed SPEC     LEVEL[:R,G,B:R,G,B[:opacity]]: +LEVEL and -LEVEL in two colours
  --color R,G,B     colour of the default surface (level = VESTA's own choice, about mean + 2 sigma)
  --no-iso          no isosurface
  --caps            fill the cut where a surface meets the edge of the range with the colour map (VESTA default; off here)
  --subtract FILE   subtract the grid in FILE (same cell and grid); repeatable
  --plane SPEC      h,k,l,d: colour-mapped cut through the grid, d = distance from the origin in A; repeatable
  --plane-range A:B value range of the cut's colour map
other
  --keep-vesta      also write OUT_STEM-<view>.vesta, to open in desktop VESTA; the grid file is copied next to it, because
                    VESTA finds it there by name
  VESTA_DIR         folder with the VESTA program (default ~/.local/opt/VESTA-gtk3, where setup.sh puts it)
"""
import argparse, fcntl, getpass, gzip, math, os, re, shutil, signal, subprocess, sys, tempfile, time

TOP = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
MODELS = {'ball': 0, 'fill': 1, 'poly': 2, 'wire': 3, 'stick': 4}


def matmul(p, q):
    return tuple(tuple(sum(p[i][k] * q[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def rotation(rx, ry, rz):
    """Screen rotation: x (right), then y (up), then z (towards the viewer)."""
    cx, sx, cy, sy, cz, sz = [f(math.radians(t)) for t in (rx, ry, rz) for f in (math.cos, math.sin)]
    X = ((1, 0, 0), (0, cx, -sx), (0, sx, cx))
    Y = ((cy, 0, sy), (0, 1, 0), (-sy, 0, cy))
    Z = ((cz, -sz, 0), (sz, cz, 0), (0, 0, 1))
    return matmul(Z, matmul(Y, X))


def view_matrix(name):
    if name == 'top':
        return TOP
    if name == 'side':
        return ((1, 0, 0), (0, 0, 1), (0, -1, 0))
    if name == 'side2':
        return ((0, 1, 0), (0, 0, 1), (1, 0, 0))
    if name == 'tilt':
        return matmul(rotation(-72, 0, 0), rotation(0, 0, -20))
    try:
        return rotation(*[float(v) for v in name.split('/')])
    except (ValueError, TypeError):
        sys.exit('unknown view %r: use top, side, side2, tilt or rx/ry/rz' % name)


class Vesta:
    """One VESTA process on its own virtual display. Later ./VESTA calls are passed on to the running one."""

    def __init__(self, path):
        self.dir = os.environ.get('VESTA_DIR') or os.path.expanduser('~/.local/opt/VESTA-gtk3')
        if not os.path.exists(os.path.join(self.dir, 'VESTA')):
            sys.exit('VESTA not found in %s: run setup.sh or set VESTA_DIR' % self.dir)
        # A running VESTA listens on the socket <program folder>/vesta_<user>, so there is one VESTA per folder: take turns
        self.x = None
        self.lock = open(os.path.join(tempfile.gettempdir(), 'vesta-render-%d.lock' % os.getuid()), 'w')
        fcntl.flock(self.lock, fcntl.LOCK_EX)
        # Start on a one-atom file, see that VESTA answers, start again if not. Only then load the real file: that may
        # take long, and a hang could not be told from a slow load.
        for i in range(3):
            try:
                self.start()
                self.save(self.ping + '.vesta', 15)
                break
            except (SystemExit, subprocess.TimeoutExpired):
                self.close()
                print('VESTA did not come up, trying again', file=sys.stderr)
        else:
            sys.exit('VESTA does not answer')
        # reading takes a few seconds per 50 MB; an unreadable file ends in an error box that nobody can close
        tmax = 30 + 3 * os.path.getsize(path) / 1e6
        try:
            self.call('-close')
            self.call('-open', path, tmax=tmax)
            self.save(self.ping + '.vesta', tmax)
        except (SystemExit, subprocess.TimeoutExpired) as e:
            self.close()
            if str(e) == 'stopped':
                raise
            sys.exit('VESTA could not read %s within %d s: check its format and name' % (path, tmax))

    def start(self):
        self.sock = os.path.join(self.dir, 'vesta_' + getpass.getuser())
        if self.listening():
            sys.exit('another VESTA is running from %s: close it first' % self.dir)
        if os.path.exists(self.sock):
            os.remove(self.sock)                # left over from a VESTA that was killed
        # Xvfb picks a free display number and writes it to the pipe, digits and newline separately: read up to the newline,
        # because Xvfb dies if the pipe is closed before that. -noreset: do not restart when a client leaves
        r, w = os.pipe()
        self.x = subprocess.Popen(['Xvfb', '-displayfd', str(w), '-noreset', '-screen', '0', '1600x1200x24', '+extension', 'GLX'],
                                  pass_fds=[w], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.close(w)
        with os.fdopen(r) as f:
            num = f.readline().strip()
        if not num:
            sys.exit('Xvfb did not start')
        # empty HOME: no saved settings from an earlier run
        self.home = tempfile.mkdtemp(prefix='vesta-home-')
        self.env = dict(os.environ, DISPLAY=':' + num, LIBGL_ALWAYS_SOFTWARE='1', HOME=self.home)
        self.ping = os.path.join(self.home, 'ping.vasp')
        with open(self.ping, 'w') as f:
            f.write('ping\n1.0\n5 0 0\n0 5 0\n0 0 5\nC\n1\nDirect\n0 0 0\n')
        self.p = subprocess.Popen(['./VESTA', '-open', self.ping], cwd=self.dir, env=self.env, start_new_session=True,
                                  stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.wait_socket(True, 60)              # a call made before this would start a second VESTA and block

    def listening(self):
        with open('/proc/net/unix') as f:
            return any(l.split()[-1] == self.sock for l in f)

    def wait_socket(self, state, tmax):
        t0 = time.time()
        while self.listening() != state:
            if time.time() - t0 > tmax:
                sys.exit('VESTA did not %s within %d s' % ('start' if state else 'stop', tmax))
            time.sleep(0.1)

    def call(self, *args, tmax=300):
        subprocess.run(['./VESTA', *args], cwd=self.dir, env=self.env, timeout=tmax,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    def write(self, args, path, done, tmax):
        """Ask VESTA to write a file. The call returns before the file exists, so wait until done(bytes) is true."""
        if os.path.exists(path):
            os.remove(path)
        self.call(*args, path, tmax=tmax)
        t0 = time.time()
        while time.time() - t0 < tmax:
            if os.path.exists(path):
                with open(path, 'rb') as f:
                    data = f.read()
                if done(data):
                    return data
            time.sleep(0.3)
        sys.exit('VESTA did not write %s within %d s' % (path, tmax))

    def save(self, path, tmax=120):
        return self.write(['-save'], path, lambda d: b'HKLPM' in d and d.endswith(b'\n'), tmax).decode()

    def export(self, path, scale, tmax=600):
        self.write(['-export_img', 'scale=%d' % scale], path, lambda d: d[-8:-4] == b'IEND', tmax)

    def close(self):
        if not self.x:
            return
        try:
            os.killpg(self.p.pid, signal.SIGTERM)       # VESTA-gui is a grandchild: end the whole group
        except ProcessLookupError:
            pass
        self.wait_socket(False, 20)
        self.x.terminate()
        self.x.wait()
        self.x = None
        shutil.rmtree(self.home, ignore_errors=True)


def block(text, key):
    """(start, end) of the lines after the line 'key', up to the next line that starts with a capital letter."""
    m = re.search(r'(?m)^%s\b.*\n' % key, text)
    if not m:
        return None
    n = re.search(r'(?m)^[A-Z]', text[m.end():])
    return m.end(), m.end() + n.start() if n else len(text)


def put(text, key, body):
    s = block(text, key)
    if not s:
        sys.exit('no %s section in the .vesta file: this VESTA version writes another format' % key)
    return text[:s[0]] + body + text[s[1]:]


def get(text, key):
    s = block(text, key)
    return text[s[0]:s[1]] if s else ''


def rgb(s):
    v = [int(x) for x in s.split(',')]
    if len(v) != 3 or not all(0 <= x <= 255 for x in v):
        raise ValueError(s)
    return v


def iso_rows(o, text, vmax):
    """Rows of ISURF: id, sign (0 both, 1 positive, 2 negative), level, R, G, B, opacity on faces, opacity on edges."""
    def level(s):
        return float(s[:-1]) / 100 * vmax if s.endswith('%') else float(s)
    rows = []
    for spec in o.iso:
        p = spec.split(':')
        v = level(p[0])
        rows.append((1 if v >= 0 else 2, abs(v), rgb(p[1]) if len(p) > 1 else [255, 255, 0], int(p[2]) if len(p) > 2 else 127))
    if o.signed:
        p = o.signed.split(':')
        v, a = abs(level(p[0])), int(p[3]) if len(p) > 3 else 160
        cp, cn = (rgb(p[1]), rgb(p[2])) if len(p) > 2 else ([255, 210, 0], [0, 190, 230])
        rows += [(1, v, cp, a), (2, v, cn, a)]
    if not rows and not o.no_iso:
        for l in get(text, 'ISURF').splitlines():
            q = l.split()
            if len(q) >= 8:
                rows.append((int(q[1]), float(q[2]), rgb(o.color) if o.color else [int(x) for x in q[3:6]], int(q[6])))
    return rows


def styled(text, o, info):
    # atoms: SITET is per site (id label radius RGB RGB alpha flag), ATOMT per element
    for spec in o.atom:
        el, val = spec.split('=')
        col, _, rad = val.partition('/')
        for key in ('SITET', 'ATOMT'):
            out = []
            for l in get(text, key).splitlines():
                q = l.split()
                if len(q) >= 10 and (q[1] == el or (key == 'SITET' and info['element'].get(q[1]) == el)):
                    if rad:
                        q[2] = '%.4f' % float(rad)
                    if col:
                        q[3:9] = [str(c) for c in rgb(col)] * 2
                    l = '  ' + ' '.join(q)
                out.append(l)
            text = put(text, key, '\n'.join(out) + '\n')
    # bonds: id A B min max search boundary polyhedra by-label style radius width R G B; boundary 0 = inside the range only
    old = [l.split() for l in get(text, 'SBOND').splitlines()]
    old = [q for q in old if len(q) > 6]
    tail = old[0][8:] if old else '0 1 0.250 2.000 127 127 127'.split()
    if o.bond:
        old = []
        for spec in o.bond:
            if spec == 'none':
                continue
            pair, *d = spec.split(':')
            a, b = pair.split('-')
            lo, hi = (0.0, float(d[0])) if len(d) == 1 else (float(d[0]), float(d[1]))
            old.append([None, a, b, '%.5f' % lo, '%.5f' % hi, '0', '1', '1'] + tail)
    for i, q in enumerate(old):
        q[0], q[6], q[7] = str(i + 1), '1' if o.reach else '0', '1' if o.polyhedra or o.model == 'poly' else '0'
    text = put(text, 'SBOND', ''.join('  ' + ' '.join(q) + '\n' for q in old) + '  0 0 0 0\n')
    if o.range:
        r = [float(v) for s in o.range.split(',') for v in s.split(':')]
        text = put(text, 'BOUND', '  ' + ' '.join('%g' % v for v in r) + '\n  0   0   0   0  0\n')
    text = re.sub(r'(?m)^MODEL\s+\d+', 'MODEL   %d' % (2 if o.polyhedra and o.model == 'ball' else MODELS[o.model]), text)
    if o.no_atoms:
        text = re.sub(r'(?m)^ATOMS .*', 'ATOMS   0  0  0', text)      # third number: show
        text = re.sub(r'(?m)^BONDS .*', 'BONDS   0', text)
        text = re.sub(r'(?m)^MODEL   \d+ +\d+', 'MODEL   0  0', text)
    if not o.cell:
        text = re.sub(r'(?m)^UCOLP\n.*', 'UCOLP\n   0   0  1.000   0   0   0', text)
    text = re.sub(r'(?m)^COMPS \d', 'COMPS %d' % o.axes, text)
    text = re.sub(r'(?m)^PROJT \d', 'PROJT %d' % o.perspective, text)
    if info['grid']:
        rows = iso_rows(o, text, max(abs(v) for v in info['range']))
        text = put(text, 'ISURF', ''.join('  %d   %d  %.6E %3d %3d %3d %3d 255\n' % (i + 1, s, v, *c, a)
                                          for i, (s, v, c, a) in enumerate(rows)) + '  0   0   0   0\n')
        for s, v, c, a in rows:
            print('isosurface %s%.4g colour %s opacity %d' % ({0: '+-', 1: '+', 2: '-'}[s], v, c, a))
        text = re.sub(r'(?m)^SECTS .*', 'SECTS  32  %d' % (o.caps or bool(o.plane)), text)
        if o.plane:
            body = ''
            for i, spec in enumerate(o.plane):
                h, k, l, d = [float(v) for v in spec.split(',')]
                body += '  %d %.6E %.6E %.6E %.6f 255 0 255 255\n' % (i + 1, h, k, l, d)
            text = put(text, 'SPLAN', body + '  0   0   0   0\n')
        if o.plane_range:
            a, b = [float(v) for v in o.plane_range.split(':')]
            text = put(text, 'SECTP', '  1 %.5E %.5E 0.0 0.0 0.0 0.0\n' % (a, b))
    return text


def with_view(text, m, zoom):
    rot = ''.join(' %9.6f %9.6f %9.6f  0.000000\n' % r for r in m) + '  0.000000  0.000000  0.000000  1.000000\n'
    return put(text, 'SCENE', rot + '  0.000   0.000\n  0.000\n  %.3f\n' % zoom)


def grid_files(text):
    """Volume files a .vesta text refers to: (factor, name) list. Names are relative to the .vesta file."""
    m = re.search(r'(?m)^IMPORT_DENSITY.*\n((?:[+-]\S+ .*\n)+)', text)
    return [] if not m else [tuple(l.split(None, 1)) for l in m.group(1).splitlines()]


def set_grid_files(text, files):
    return re.sub(r'(?m)^(IMPORT_DENSITY.*\n)(?:[+-]\S+ .*\n)+',
                  lambda k: k.group(1) + ''.join('%s %s\n' % f for f in files), text)


def link(src, folder, name):
    """Put src into folder under name (unpacked if .gz) and return its path there."""
    dst = os.path.join(folder, name[:-3] if name.endswith('.gz') else name)
    if name.endswith('.gz'):
        with gzip.open(src) as a, open(dst, 'wb') as b:
            shutil.copyfileobj(a, b)
    else:
        os.symlink(src, dst)
    return dst


def main():
    p = argparse.ArgumentParser(usage=__doc__.replace('%', '%%'), add_help=False)
    p.add_argument('-h', '--help', action='store_true')
    p.add_argument('input'); p.add_argument('stem')
    p.add_argument('--view', default='top'); p.add_argument('--zoom', type=float, default=1.0)
    p.add_argument('--scale', type=int, default=4)
    p.add_argument('--model', choices=MODELS, default='ball')
    for f in ('trim', 'perspective', 'reach', 'polyhedra', 'no-atoms', 'cell', 'axes', 'no-iso', 'caps', 'keep-vesta'):
        p.add_argument('--' + f, action='store_true')
    for f in ('range', 'signed', 'color', 'plane-range'):
        p.add_argument('--' + f)
    for f in ('atom', 'bond', 'iso', 'subtract', 'plane'):
        p.add_argument('--' + f, action='append', default=[])
    if set(sys.argv[1:]) & {'-h', '--help'}:
        return print(__doc__)
    o = p.parse_args()
    src, stem = os.path.abspath(o.input), os.path.abspath(o.stem)
    for f in [src] + o.subtract:
        if not os.path.isfile(f):
            sys.exit('no such file: ' + f)                          # VESTA itself would just open empty
    views = [(v, view_matrix(v)) for v in o.view.split(',')]
    os.makedirs(os.path.dirname(stem), exist_ok=True)

    signal.signal(signal.SIGTERM, lambda *a: sys.exit('stopped'))   # so that a kill also ends VESTA and Xvfb
    work = tempfile.mkdtemp(prefix='vesta-')
    v = None
    try:
        # .vesta files name their grid relative to themselves: work in one folder that links to the inputs
        if src.endswith('.vesta'):
            text0 = open(src).read()
            for _, name in grid_files(text0):
                q = os.path.join(os.path.dirname(src), name)
                os.symlink(os.path.abspath(q), os.path.join(work, os.path.basename(name)))
            text0 = set_grid_files(text0, [(f, os.path.basename(n)) for f, n in grid_files(text0)])
            local = os.path.join(work, 'input.vesta')
            open(local, 'w').write(text0)
        else:
            local = link(src, work, os.path.basename(src))
            if o.range and local.endswith('.cube'):
                print('note: VESTA takes a .cube as a molecule and does not repeat its atoms; for a crystal run prep.py xsf first')
        v = Vesta(local)
        text = v.save(os.path.join(work, 'raw.vesta'))
        grids = grid_files(text)
        if not re.search(r'(?m)^STRUC\n\s+[1-9]', text) and not grids:
            sys.exit('VESTA read no atoms and no grid from ' + src)
        for i, f in enumerate(o.subtract):
            local = link(os.path.abspath(f), work, 'sub%d-%s' % (i, os.path.basename(f)))
            grids.append(('-1.000000', os.path.basename(local)))
        if o.subtract:
            f = os.path.join(work, 'sum.vesta')                     # load once more to get the range of the difference
            t = set_grid_files(text, grids)
            for key in ('ISURF', 'TEX3P', 'SECTP'):                 # stored ranges and levels are those of the first file
                b = block(t, key)
                t = t[:t.rindex(key, 0, b[0])] + t[b[1]:]
            open(f, 'w').write(t)
            v.call('-close'); v.call('-open', f)
            text = v.save(os.path.join(work, 'raw2.vesta'))
        info = dict(grid=bool(grids), range=(0.0, 0.0),
                    element={q[2]: q[1] for q in (l.split() for l in get(text, 'STRUC').splitlines()) if len(q) > 7})
        if grids:
            q = get(text, 'SECTP').split()
            info['range'] = (float(q[1]), float(q[2]))
            print('grid values %.6g to %.6g (as VESTA holds them)' % info['range'])
        text = styled(text, o, info)
        for name, m in views:
            tag = name.replace('/', '_')
            f, png = os.path.join(work, 'view-%s.vesta' % tag), '%s-%s.png' % (stem, tag)
            t = with_view(text, m, o.zoom)
            open(f, 'w').write(t)
            v.call('-close'); v.call('-open', f)
            back = v.save(os.path.join(work, 'check.vesta'))        # also waits until the file is loaded
            if get(back, 'SCENE').split()[:3] != get(t, 'SCENE').split()[:3]:
                sys.exit('VESTA did not load the edited settings for view ' + name)
            if len(grid_files(back)) != len(grids):
                sys.exit('VESTA dropped the grid data for view ' + name)
            v.export(png, o.scale)
            if o.trim:
                from PIL import Image, ImageChops
                im = Image.open(png).convert('RGB')
                b = ImageChops.difference(im, Image.new('RGB', im.size, (255, 255, 255))).getbbox()
                if b:
                    w = 5 * o.scale
                    im.crop((max(b[0] - w, 0), max(b[1] - w, 0), min(b[2] + w, im.width), min(b[3] + w, im.height))).save(png)
            if o.keep_vesta:
                out = '%s-%s.vesta' % (stem, tag)
                for _, n in grids:
                    a, b = os.path.realpath(os.path.join(work, n)), os.path.join(os.path.dirname(out), n)
                    if a != os.path.realpath(b):
                        shutil.copyfile(a, b)
                open(out, 'w').write(t)
            print(png)
    finally:
        if v:
            v.close()
        shutil.rmtree(work, ignore_errors=True)


if __name__ == '__main__':
    main()
