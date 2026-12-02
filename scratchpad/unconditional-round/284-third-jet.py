"""A zero-lift, third-order contact exclusion at native radius 457/200."""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from math import comb, factorial
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
lifted = import_module("283-lifted-walls")
curve = lifted.front.curve
forward = lifted.front.s.forward
front = forward.rear.front
pair = front.paired
Iv, Cx, const = pair.Iv, pair.Cx, pair.const

RADIUS = F(457, 200)
ORDER = 24
PANEL = 65
RIGHT = F(15, 8)
WIDTH = F(1, 65536)
BREAK = F(5, 16)
PHASE_PARTS = 16
CURVATURE_PARTS = 4


def real_rows(z):
    def endpoints(part):
        re, im = part(z.re), part(z.im)
        return np.stack((re, im), axis=2).reshape(
            re.shape[0], 2 * re.shape[1], *re.shape[2:]
        )

    return Iv(endpoints(lambda v: v.lo), endpoints(lambda v: v.hi))


def angular_modes(x, y):
    radius = (x.sqr() + y.sqr()).sqrt()
    center = radius.mid()
    distance = Iv((radius - Iv(center)).mag())
    at_center = pair.fit.extended_hankel(np.array([center]), ORDER + 4)
    at_lower = pair.fit.extended_hankel(np.array([radius.lo]), ORDER + 4)
    unit = Cx(x / radius, y / radius)
    powers = [Cx(Iv(1))]
    for _ in range(ORDER + 3):
        powers.append(powers[-1] * unit)

    modes = {}
    for k in range(-ORDER - 3, ORDER + 4):
        n = abs(k)
        value = pair.w.jets.inflate(
            at_center[n][0], distance * Iv(at_lower[n + 1][0].absup())
        )
        turn = powers[n] if k >= 0 else pair.w.jets.conj(powers[n]) * (-1) ** n
        modes[k] = value * turn
    return modes


def derivatives(table, directions):
    """Apply Cartesian derivatives by signed cylindrical-order shifts."""
    coefficients = {0: Cx(Iv(1))}
    for u, v in directions:
        updated = {}
        for k, z in coefficients.items():
            for new_order, weight in (
                (k + 1, Cx(-u / 2, v / 2)),
                (k - 1, Cx(u / 2, v / 2)),
            ):
                updated[new_order] = updated.get(new_order, Cx(Iv(0))) + weight * z
        coefficients = updated
    values = {
        n: sum((z * table[n + k] for k, z in coefficients.items()), Cx(Iv(0)))
        for n in range(-ORDER, ORDER + 1)
    }
    cosine, sine = [], []
    for n in range(ORDER + 1):
        negative = values[-n] * (-1) ** n
        cosine.append((values[n] + negative) / 2)
        sine.append(-(values[n] - negative).timesi() / 2)
    return pair.pack(cosine), pair.pack(sine)


def tail_moments(anchor):
    """The exact 162 geometric tail with angular moments through degree six."""
    trace = pair.w.trace
    near = trace.ratio_previous(ORDER, RADIUS)
    far = trace.ratio_previous(ORDER, anchor)
    z = ((2 * ORDER / anchor + far) / (2 * ORDER / RADIUS - near)) ** 2
    assert 0 < z < 1 and anchor > 1
    sums = [z / (1 - z)]
    stirling = [1]
    for p in range(1, 7):
        stirling = [0] + [
            stirling[j - 1] + (j * stirling[j] if j < len(stirling) else 0)
            for j in range(1, p + 1)
        ]
        sums.append(
            sum(
                factorial(j) * stirling[j] * z**j / (1 - z) ** (j + 1)
                for j in range(1, p + 1)
            )
        )
    bounds = trace.tail_bounds(RADIUS, anchor, ORDER)
    weighted = []
    for p in (0, 2, 4, 6):
        poly = sum(
            comb(p, j) * (1 + ORDER / anchor) ** (p - j) * sums[j] / anchor**j
            for j in range(p + 1)
        )
        weighted.append(const(bounds[2, 0] * poly / sums[0]).sqrt())
    return weighted, const(bounds[0, 0]).sqrt()


def prepare():
    left = RIGHT - WIDTH
    middle = (left + RIGHT) / 2
    ymid, slope_mid, _ = curve.graph(middle)
    xx = pair.interval(left, RIGHT)
    yy = pair.interval(
        min(curve.graph(x)[0] for x in (left, RIGHT)),
        ymid + abs(slope_mid) * WIDTH / 2 + WIDTH,
    )
    slope = pair.interval(curve.graph(RIGHT)[1], curve.graph(left)[1])
    tangent = (Iv(1), slope)
    normal = (-slope, Iv(1))
    vertical = (Iv(0), Iv(1))
    table = angular_modes(xx, yy)
    readings = [
        derivatives(table, directions)
        for directions in (
            (),
            (tangent,),
            (tangent, tangent),
            (normal,),
            (vertical,),
            (tangent, tangent, tangent),
            (tangent, vertical),
        )
    ]
    factor = 3 * (1 + slope.sqr())
    cosine, sine = (
        pair.pack(
            [*([reading[k] for reading in readings[:-1]]), readings[-1][k] * factor]
        )
        for k in (0, 1)
    )
    sinx, cosx = pair.w.wall.trig(xx)
    wave = Cx(cosx, sinx)
    incident = pair.pack(
        [
            wave,
            wave.timesi(),
            -wave,
            -wave.timesi() * slope,
            wave * 0,
            -wave.timesi(),
            wave * 0,
        ]
    )
    K, D, M = front.features((cosine, sine, incident))
    mode = K[0][:, 3:]
    gram = mode @ mode.swapaxes(1, 2)
    linear = D[0] - mode @ K[0][:, :3].swapaxes(1, 2)
    radial_lower = (xx.sqr() + yy.sqr()).sqrt().lo
    anchor = F(int(float(radial_lower) * 16), 16)
    assert float(anchor) <= radial_lower
    (h0, h1, h2, h3), drive_tail = tail_moments(anchor)
    length = (1 + slope.sqr()).sqrt()
    # For n>24 and j<=2, the Hankel recurrence bounds each forward shift
    # by 3(1+n/r). Sum absolute signed-order coefficients for each jet.
    h1, h2, h3 = h1 * 3, h2 * 9, h3 * 27
    growth = [
        h0,
        h1 * length,
        h2 * length.sqr(),
        h1 * length,
        h1,
        h3 * length.sqr() * length,
        3 * length.sqr() * h2 * length,
    ]
    return gram, linear, K, D, M, growth, drive_tail


def transfer(sine, cosine, rho):
    lo = np.zeros((8, 14))
    hi = lo.copy()
    lo[:4, :4] = hi[:4, :4] = np.eye(4)
    entries = [
        (4, 4, 1 - rho),
        (5, 5, 1 - rho),
        (4, 6, -rho),
        (5, 7, -rho),
        (6, 8, cosine),
        (6, 9, sine),
        (7, 10, cosine * (1 - rho)),
        (7, 11, sine * (1 - rho)),
        (7, 12, -cosine * rho),
        (7, 13, -sine * rho),
    ]
    for row, column, value in entries:
        lo[row, column], hi[row, column] = value.lo, value.hi
    return Iv(lo, hi)


def test(data, angle_lo, angle_hi, rho_lo, rho_hi):
    gram, linear, K, D, M, growth, drive_tail = data
    sine, cosine = pair.w.wall.trig(pair.w.wall.PI * pair.interval(angle_lo, angle_hi))
    transfer_mid = transfer(sine, cosine, pair.interval(rho_lo, rho_hi)).mid()
    guide = transfer_mid @ gram @ transfer_mid.T
    index = np.arange(8)
    guide[:, index, index] *= 1 + 2**-14
    V = np.linalg.solve(guide, transfer_mid @ linear)
    _, bank = front.setup()
    identity = np.broadcast_to(np.eye(3), (len(front.ROWS), 3, 3))
    forms = []
    for c in (cosine.lo, cosine.hi):
        for s in (sine.lo, sine.hi):
            for rho in (rho_lo, rho_hi):
                tr = transfer(Iv(s), Iv(c), const(rho))
                W = pair.enclose(
                    *pair.product(
                        pair.bounds(Iv(tr.lo.T, tr.hi.T)), (V, np.zeros_like(V))
                    )
                )
                Z = Iv(
                    np.concatenate((identity, W.lo), axis=1),
                    np.concatenate((identity, W.hi), axis=1),
                )
                prod = pair.product(pair.transpose(K), pair.bounds(Z))
                cost = pair.enclose(*pair.product(pair.transpose(prod), prod))
                lin = pair.enclose(*pair.product(pair.transpose(pair.bounds(W)), D))
                norm = bank[10][:, None] * Iv([1, 0, 0]) * drive_tail
                for i, weight in enumerate(growth):
                    norm = norm + Iv(Cx(W[:, 2 * i], W[:, 2 * i + 1]).absup()) * weight
                H = (
                    M
                    + lin
                    + Iv(lin.lo.swapaxes(-1, -2), lin.hi.swapaxes(-1, -2))
                    - cost
                )
                H = (
                    H
                    - 3 * bank[9][:, None, None] * Iv(identity) * norm.sqr()[:, None, :]
                )
                H = front.common_coordinates(H, bank[0])
                forms.append(
                    [
                        H[:, i, j]
                        for i, j in ((0, 0), (1, 0), (2, 0), (1, 1), (2, 1), (2, 2))
                    ]
                )
    return front.projective.projective(front.projective.stack(forms), depth=7)


def floor():
    left = RIGHT - WIDTH
    l, r = curve.cuts()[PANEL : PANEL + 2]
    assert l <= left < RIGHT <= r
    second = curve.graph((l + r) / 2)[2]
    slope = max(abs(curve.graph(x)[1]) for x in (left, RIGHT))
    return F((-second / (1 + slope * slope - second) * 2**16).__floor__(), 2**16)


def verify_low(job):
    stage, band = job
    curve.geometry()
    lower = floor()
    angle_lo, angle_hi = F(stage, PHASE_PARTS), F(stage + 1, PHASE_PARTS)
    rho_lo, rho_hi = (
        lower + (BREAK - lower) * i / CURVATURE_PARTS for i in (band, band + 1)
    )
    rows = [[v / 4 for v in t] for t in lifted.front.ROWS[str(PANEL)]]
    pair.A = RADIUS
    pair.setup.cache_clear()
    pair.setup()
    base = pair.lib.BASE_BANK(RADIUS, 0, 1)
    bank = pair.lib.augment(RADIUS, tuple(z[:0] for z in base), rows)
    with patch.multiple(
        front, ROWS=rows, setup=lambda: (pair.w, bank), real_rows=real_rows
    ):
        data = prepare()
        tasks = [(angle_lo, angle_hi, rho_lo, rho_hi, 0)]
        count = nodes = 0
        while tasks:
            a, b, c, d, depth = tasks.pop()
            passed, work = test(data, a, b, c, d)
            nodes += work
            if passed:
                count += 1
            elif depth == 16:
                raise RuntimeError(
                    f"Unresolved angular and curvature intervals {(a, b, c, d)}"
                )
            elif (b - a) * 4 > d - c:
                m = (a + b) / 2
                tasks.extend(((a, m, c, d, depth + 1), (m, b, c, d, depth + 1)))
            else:
                m = (c + d) / 2
                tasks.extend(((a, b, c, m, depth + 1), (a, b, m, d, depth + 1)))
    return count, nodes


class Done(Exception):
    """Return a local subdomain proof without accepting the enclosing panel."""


def verify_high():
    def patch_only(_cell, ratios):
        del ratios
        data = front.prepare((RIGHT - WIDTH, RIGHT, F(0), WIDTH))
        tasks = [(float(BREAK), 1.0, 0)]
        count = nodes = 0
        while tasks:
            lo, hi, depth = tasks.pop()
            mid = (lo + hi) / 2
            gram, linear = data[0]
            t = front.transfer(mid)
            guide = t @ gram @ t.T
            for ridge in (2**-14, 2**-9, 2**-4):
                g = guide.copy()
                k = np.arange(6)
                g[:, k, k] *= 1 + ridge
                v = np.linalg.solve(g, t @ linear)
                passed, work = front.projective_test(data, v, (lo, hi))
                nodes += work
                if passed:
                    break
            if passed:
                count += 1
            elif depth == 12:
                raise RuntimeError(f"Unresolved upper curvature interval {(lo, hi)}")
            else:
                tasks.extend(((lo, mid, depth + 1), (mid, hi, depth + 1)))
        raise Done(count, nodes)

    with patch.object(forward, "adaptive_cell", patch_only):
        try:
            lifted.verify((PANEL, 0, 1), RADIUS, F(0))
        except Done as stopped:
            return tuple(stopped.args)
    raise AssertionError("The local upper-curvature check did not run")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    curve.geometry()
    pieces = [(i, j) for j in range(CURVATURE_PARTS) for i in range(PHASE_PARTS)]
    with ProcessPoolExecutor(args.jobs) as pool:
        results = list(pool.map(verify_low, pieces))
    low = tuple(map(sum, zip(*results)))
    high = verify_high()
    print(
        f"Zero lift on [{RIGHT - WIDTH},{RIGHT}], offsets [0,{WIDTH}], curvature [{floor()},1]."
    )
    print(
        f"Third-jet leaves and projective nodes {low}; second-order leaves and nodes {high}."
    )
