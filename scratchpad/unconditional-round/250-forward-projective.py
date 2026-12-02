"""Certify the common physical monopole on rectangular forward-contact regions."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise, product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
paired = import_module("244-paired-graph")
projective = import_module("230-projective-monopole")
front = import_module("246-forward-cap")
Iv, Cx, const, pack = paired.Iv, paired.Cx, paired.const, paired.pack
A = F(56, 25)
N = 24
CENTER = -1.125 - 0.375j
MARGIN = 2.0**-12
ROWS = (
    (256, 166, 112), (146, 180, 140), (118, 199, 101), (118, 196, 122),
    (512, 166, 64), (218, 152, 111), (243, 160, 114), (117, 197, 100),
    (512, 90, 64), (119, 198, 120), (144, 166, 112), (233, 163, 118),
    (215, 158, 117), (163, 184, 88), (210, 156, 116),
)


@cache
def setup():
    paired.A = A
    paired.setup()
    engine = paired.jet.w
    assert engine.wall.ORDER == N
    base = paired.lib.BASE_BANK(A, 1, 0)
    bank = paired.lib.augment(A, tuple(v[:0] for v in base), ROWS)
    projective.MARGIN = MARGIN
    return engine, bank


def stack(items, axis=0):
    return Iv(np.stack([v.lo for v in items], axis=axis),
              np.stack([v.hi for v in items], axis=axis))


@cache
def point(x, y):
    """Symbols of U, U_y, U_yy and U_x at a rational Cartesian vertex."""
    w, _ = setup()
    rad = (const(x).sqr() + const(y).sqr()).sqrt()
    center = rad.mid()
    error = Iv((rad - Iv(center)).mag())
    raw = paired.fit.extended_hankel(np.array([center]), N + 3)
    lower = paired.fit.extended_hankel(np.array([rad.lo]), N + 3)
    hankel = [w.jets.inflate(v[0], error * Iv(lower[n + 1][0].absup()))
              for n, v in enumerate(raw[:-1])]
    unit = Cx(const(x) / rad, const(y) / rad)
    angular = [Cx(Iv(1))]
    for _ in range(N + 2):
        angular.append(angular[-1] * unit)

    def mode(n):
        k = abs(n)
        phase = angular[k] if n >= 0 else w.jets.conj(angular[k]) * (-1)**k
        return hankel[k] * phase

    def derivatives(n):
        lo, hi = mode(n - 1), mode(n + 1)
        return (mode(n), (lo + hi).timesi() * 0.5,
                -(mode(n - 2) + 2 * mode(n) + mode(n + 2)) * 0.25,
                (lo - hi) * 0.5)

    cosine, sine = [], []
    for n in range(N + 1):
        positive = derivatives(n)
        negative = [z * (-1)**n for z in derivatives(-n)]
        cosine.append([(v + z) * 0.5 for v, z in zip(positive, negative)])
        sine.append([(v - z).timesi(-1) * 0.5 for v, z in zip(positive, negative)])

    def by_derivative(modes):
        return pack([pack([mode[j] for mode in modes]) for j in range(4)])

    sn, cs = w.wall.trig(const(x))
    plane = Cx(cs, sn)
    return by_derivative(cosine), by_derivative(sine), pack([plane, plane*0, plane*0, plane.timesi()])


def symbols(cell):
    w, _ = setup()
    left, right, bottom, top = cell
    assert 0 < left <= right and 0 <= bottom <= top
    anchor = F((left * 16).__floor__(), 16)
    assert F.from_float(float(anchor)) == anchor <= left
    lower = paired.fit.extended_hankel(np.array([float(anchor)]), N + 4)
    lengths = const(((right-left)**2 + (top-bottom)**2) / 8)
    errors = pack([pack([Iv(lower[n+d+2][0].absup()) * lengths for n in range(N+1)])
                   for d in (0, 1, 2, 1)])
    incident_errors = pack([lengths, Iv(0), Iv(0), lengths])
    corners = []
    for x, y in product((left, right), (bottom, top)):
        C, S, P = point(x, y)
        corners.append((w.jets.inflate(C, errors), w.jets.inflate(S, errors),
                        w.jets.inflate(P, incident_errors)))
    return point((left+right)/2, (bottom+top)/2), corners, w.jets.tail_table(A, anchor)


def real_rows(z):
    """Two real rows per jet, leading array axis indexed by multiplier."""
    def component(part):
        re, im = part(z.re), part(z.im)
        return np.stack((re, im), axis=2).reshape(re.shape[0], 8, *re.shape[2:])
    return Iv(component(lambda v: v.lo), component(lambda v: v.hi))


def features(symbol):
    _, bank = setup()
    C, S, P = symbol
    ph, lx, ly, t, h, g, aa, bb, off, *_ = bank
    blocks = []
    for cosine, values in ((True, C), (False, S)):
        finite = values[None, :, 1:] * ph[:, None, None]
        X, Y = real_rows(finite), real_rows(finite.timesi())
        padding = np.zeros((len(ROWS), 3, N))
        def with_linear(rows, drive):
            lo, hi = padding.copy(), padding.copy()
            if cosine:
                lo[:, 0], hi[:, 0] = drive.lo[:, 1:], drive.hi[:, 1:]
            return Iv(np.concatenate([lo, rows.lo], axis=1),
                      np.concatenate([hi, rows.hi], axis=1))
        X, Y = with_linear(X, lx), with_linear(Y, ly)
        blocks.extend([X*t[:, None, :], (Y + X*g[:, None, :])*h[:, None, :]])
    K = Iv(np.concatenate([z.lo for z in blocks], axis=-1),
           np.concatenate([z.hi for z in blocks], axis=-1))
    monopole = C[None, :, 0] * ph[:, None]
    incident = P[None, :] * Cx(Iv(np.ones((len(ROWS), 1))))
    D = stack([real_rows(incident), real_rows(monopole), real_rows(monopole.timesi())], -1)
    M = stack([stack([aa*0, lx[:, 0], ly[:, 0]], -1),
               stack([lx[:, 0], aa, off], -1), stack([ly[:, 0], off, bb], -1)], 1)
    return paired.bounds(K), paired.bounds(D), M


def transfer(rho):
    T = np.zeros((6, 8))
    T[:4, :4] = np.eye(4)
    T[4, 4] = T[5, 5] = 1 - rho
    T[4, 6] = T[5, 7] = -rho
    return T


def prepare(cell):
    middle, corners, tail = symbols(cell)
    entries = [features(v) for v in corners]
    (K, _), (D, _), M = features(middle)
    def batch(i):
        return tuple(np.stack([f[i][k] for f in entries]) for k in range(2))
    F0, L = K[:, 3:], K[:, :3]
    G = F0 @ F0.swapaxes(-1, -2)
    E = D - F0 @ L.swapaxes(-1, -2)
    return (G, E), batch(0), batch(1), M, tail


def dual(guide, rho):
    G, E = guide
    T = transfer(rho)
    projected = T @ G @ T.T
    diagonal = np.arange(6)
    projected[:, diagonal, diagonal] += 1e-12*np.max(projected[:, diagonal, diagonal], axis=1)[:, None]
    return np.linalg.solve(projected, T @ E)


def common_coordinates(H, ph):
    # The unshifted row uses its own rotated b0. Map all rows to (1, Re(b0-CENTER), Im(b0-CENTER)).
    u, v = ph.re, ph.im
    one, zero = u*0+1, u*0
    cx, cy = CENTER.real, CENTER.imag
    transform = stack([stack([one, zero, zero], -1), stack([u*cx + v*cy, u, v], -1),
                       stack([-v*cx + u*cy, -v, u], -1)], 1)
    tr = paired.bounds(transform)
    return paired.enclose(*paired.product(paired.transpose(tr), paired.product(paired.bounds(H), tr)))


def projective_test(data, V, endpoints):
    _, bank = setup()
    _, K, D, M, tails = data
    forms = []
    for rho in endpoints:
        # All transfers at proof endpoints are exact binary dyadics.
        W = paired.enclose(*paired.product(paired.bounds(Iv(transfer(rho).T)), (V, np.zeros_like(V))))
        identity = np.broadcast_to(np.eye(3), (len(ROWS), 3, 3))
        Z = Iv(np.concatenate([identity, W.lo], axis=1), np.concatenate([identity, W.hi], axis=1))
        product = paired.product(paired.transpose(K), paired.bounds(Z))
        cost = paired.enclose(*paired.product(paired.transpose(product), product))
        linear = paired.enclose(*paired.product(paired.transpose(paired.bounds(W)), D))
        norm = Iv(np.zeros((len(ROWS), 3)))
        separate = tails.get("primitive_weights")
        for i, growth in enumerate((1, 2, 4, 2) if separate is None else separate):
            norm = norm + Iv(Cx(W[:, 2*i], W[:, 2*i+1]).absup()) * growth
        if separate is None:
            norm = norm*tails[2, 4].sqrt()
        norm = norm + bank[10][:, None]*Iv([1, 0, 0])*tails[0, 0].sqrt()
        H = M + linear + Iv(linear.lo.swapaxes(-1, -2), linear.hi.swapaxes(-1, -2)) - cost
        H = H - 3*bank[9][:, None, None]*Iv(identity)*norm.sqr()[:, None, :]
        H = common_coordinates(H, bank[0])
        lower = ((0, 0), (1, 0), (2, 0), (1, 1), (2, 1), (2, 2))
        forms.extend([[H[corner, :, i, j] for i, j in lower] for corner in range(4)])
    return projective.projective(projective.stack(forms), depth=7)


def verify(cell):
    data = prepare(cell)
    work = [(0.0, 1.0, 0)]
    leaves = nodes = 0
    while work:
        lo, hi, depth = work.pop()
        mid = (lo + hi) / 2
        passed, count = projective_test(data, dual(data[0], mid), (lo, hi))
        nodes += count
        if passed:
            leaves += 1
        elif depth == 9:
            return False, leaves, nodes
        else:
            work.extend([(mid, hi, depth+1), (lo, mid, depth+1)])
    return True, leaves, nodes


def split(cell):
    l, r, b, t = cell
    if r-l >= t-b:
        mid = (l+r)/2
        return (l, mid, b, t), (mid, r, b, t)
    mid = (b+t)/2
    return (l, r, b, mid), (l, r, mid, t)


def cover(cells, jobs):
    leaves = curvature = nodes = 0
    with ProcessPoolExecutor(jobs) as pool:
        for depth in range(13):
            children = []
            for cell, (good, count, chart) in zip(cells, pool.map(verify, cells)):
                if good:
                    leaves += 1
                    curvature += count
                    nodes += chart
                else:
                    children.extend(split(cell))
            print(f"Level {depth}: {len(cells)} tiles, {len(children)//2} unresolved.", flush=True)
            if not children:
                print(f"Certified {leaves} spatial tiles, {curvature} curvature leaves and {nodes} projective nodes.")
                return
            cells = children
    raise RuntimeError("unresolved spatial cells")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--box", nargs=4, type=F, metavar=("XMIN", "XMAX", "YMIN", "YMAX"))
    args = parser.parse_args()
    cap = front.CAP
    xs = [cap, cap+F(1, 32), cap+F(1, 8), cap+F(3, 8), cap+F(3, 4), F(57, 8)]
    cells = [tuple(args.box)] if args.box else [(l, r, F(0), F(3,32)) for l,r in pairwise(xs)]
    cover(cells, args.jobs)
