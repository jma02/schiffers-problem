"""One-wave identification from a bounded measured monopole near disk resonance."""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from math import comb, factorial
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
walls = import_module("182-real-jets")
wall, jets, trace = walls.wall, walls.jets, walls.trace
Iv, Cx, const = walls.Iv, walls.Cx, walls.const
ORDER = wall.ORDER
RADIUS = F(481, 200)  # 2.405 exceeds the first positive zero of J_0.
EPS = F(1, 32)
COST = F(1, 16)
ASPECT = (F(41, 8), F(33, 8), F(53, 16))   # right, left, and upper caps
ROWS = [(1, 0, ASPECT[0]), (-1, 0, ASPECT[1]), (0, 1, ASPECT[2])]
CANDIDATES = [(1, 0, 0), (2, 0, 0), (4, 0, 0),
              (1, .25, 0), (1, .25, 12), (2, .25, 12),
              (1, .5, 0), (1, .5, 12), (1.25, .25, 0)]


@lru_cache(maxsize=None)
def tails_at(radius, anchor):
    """Bounds on every angular order beyond ORDER, using only positive-order J."""
    N = ORDER
    rows = trace.bessel_rows(radius, N)
    y = rows[-1][1]
    assert y[1] < rows[-2][1][0] < 0
    # The Y recurrence propagates increasing magnitudes, with consecutive inverse
    # ratio at most ca. Nicholson's bound gives the corresponding cr for H(anchor).
    ca, cr = trace.ratio_previous(N, radius), trace.ratio_previous(N, anchor)
    assert -rows[-2][1][0] / -y[1] <= ca and 1/(2*N/radius - ca) <= ca
    q = (radius / 2)**N / (factorial(N) * -y[1])
    h = trace.usqrt(trace.hankel2_upper(anchor, N)[N])
    result = {}
    for j in (0, 1, 2):
        # Consecutive ratios of [(radius/2)^m/m!]/|Y_m(radius)| times |H_m|^j.
        ratio = (radius**2 / (4 * (1 - radius*ca/(2*N)))
                 * F(N)**(j-2) * (2/anchor + cr/N)**j)
        assert 0 < ratio < 1
        z = ratio
        sums = [z/(1-z), z/(1-z)**2, z*(1+z)/(1-z)**3,
                z*(1+4*z+z*z)/(1-z)**4, z*(1+11*z+11*z*z+z**3)/(1-z)**5]
        for power in range(5):
            poly = sum(comb(power, k)*(1+N/anchor)**(power-k)*sums[k]/anchor**k
                       for k in range(power+1))
            result[j, power] = Iv(0, const(2*q*h**j*poly).hi)
    return result


@lru_cache(maxsize=None)
def bank(radius, eps, cost):
    """Replace just s_0 by zero. Its possible positive cost is charged to the budget."""
    rows = trace.bessel_rows(radius, ORDER)
    js = [Iv(const(lo).lo, const(hi).hi) for (lo, hi), _ in rows]
    ys = [Iv(const(lo).lo, const(hi).hi) for _, (lo, hi) in rows]
    assert js[0].hi < 0 and all(j.lo > 0 for j in js[1:])
    assert ys[-1].hi < ys[-2].lo < 0 and 2 * ORDER / radius > 2
    s = walls.pack([Iv(0)] + [y / j for y, j in zip(ys[1:], js[1:])])
    n = np.arange(ORDER + 1)
    w = 1. + (n > 0)
    result = []
    for lam, eta, k in CANDIDATES:
        # An additional diagonal penalty confines the common coefficient in |b_0|<=eps.
        nu = 128
        penalty = np.where(n == 0, nu, 0.)
        aa = lam - s * (1 + Iv(eta)) + Iv(penalty)
        bb = lam - s * (1 - Iv(eta)) + Iv(penalty)
        det = aa * bb - Iv(eta).sqr()
        assert np.all(aa.lo > 0) and np.all(det.lo > 0)
        u, v, z = bb / det, eta / det, aa / det
        t, h, g = (Iv(w) / aa).sqrt(), (z * w).sqrt(), eta / aa
        sn, cs = wall.trig(wall.PI * (k / 16))
        ph = Cx(cs, sn)
        A = ph * walls.boxed(1j ** n)
        lx, ly = A.re * lam - A.im * (1 + Iv(eta)), A.im * lam + A.re * (1 - Iv(eta))
        mx, my = -(u * lx + v * ly) * .5, -(v * lx + z * ly) * .5
        mu = Cx(mx, my) * jets.conj(ph) * w
        budget = sum((-(lx*mx + ly*my)[i] * (w[i] / 2) for i in n), Iv(0))
        budget += const(nu * eps**2) + (1 + Iv(eta)) * const(cost)
        inv = 1 / (1 - Iv(eta))
        ct = (lam + 1 + Iv(eta)) * inv * .5
        tail = tails_at(radius, F(5, 2))[0, 0]
        budget += (lam + 1 + Iv(eta)).sqr() * inv * .25 * tail
        result.append((mu, t, h, g, jets.conj(ph), budget, ct, inv))

    return tuple((walls.cpack if i in (0, 4) else walls.pack)([r[i] for r in result])
                 for i in range(8))


def far_guard(radius, eps, cost):
    anchor = F(32)
    mu, t, _, _, _, budget, ct, inv = bank(radius, eps, cost)
    # Row zero has eta=0, so the cos/sin covariance is w/(lambda-s_n).
    assert CANDIDATES[0] == (1, 0, 0)
    h = [const(v).sqrt() for v in trace.hankel2_upper(anchor, ORDER)]
    tails = tails_at(radius, anchor)
    center = sum((Iv(mu[0, n].absup()) * v for n, v in enumerate(h)), Iv(0))
    center += ct[0] * tails[1, 0]
    var = sum(((t[0, n] * v).sqr() for n, v in enumerate(h)), Iv(0))
    var += inv[0] * tails[2, 0]
    limit = center + (budget[0] * var).sqrt()
    print(f"For r >= {anchor} the scattered modulus is at most {limit.hi:.8f}.", flush=True)
    assert limit.hi < 1
    return anchor


def excluded(radius, eps, cost, facet, ri, ti, nr, nt):
    nx, ny, _ = facet
    b = bank(radius, eps, cost)
    data = walls.symbols(ri, ti, nr, nt, nx, ny)
    prep = walls.proxy(b, data)
    anchors = tuple(F(v, 4) for v in range(10, 25)) + tuple(map(F, (8, 12, 16)))
    lower = wall.START + (wall.END - wall.START) * ri / nr
    ix = np.searchsorted([float(a) for a in anchors], lower, side="right") - 1
    tails = {k: wall.choice([tails_at(radius, r)[k] for r in anchors], ix)
             for k in [(1, 1), (1, 2), (2, 2), (2, 4)]}
    ii = np.arange(len(ri))
    left, _, first, _, _, budget = prep
    r = np.argmax(first / budget, axis=1)
    f = left[ii,r]
    co = np.column_stack((f[:,0]-1j*f[:,1], f[:,2]-1j*f[:,3], np.zeros(len(f))))
    first_tail = {(1, 2): tails[1, 1], (2, 4): tails[2, 2]}
    first_only = walls.endpoint(b, data, first_tail, ii, r, co, np.zeros(len(ii)))
    ii = ii[~first_only]
    lo, hi = np.zeros(len(ii)), np.ones(len(ii))
    passed = np.ones(len(ri), dtype=bool)
    for depth in range(9):
        if not len(ii):
            break
        mid = (lo + hi) / 2
        row, coef = walls.dual(prep, ii, mid)

        def check(at):
            return walls.endpoint(b, data, tails, ii, row, coef, at)

        good = check(lo) & check(hi)
        cut = ~good & check(mid) if depth < 8 else np.zeros(len(ii), dtype=bool)
        passed[ii[~(good | cut)]] = False
        cut &= passed[ii]
        ii = np.repeat(ii[cut], 2)
        lo, hi = (np.column_stack((lo[cut], mid[cut])).ravel(),
                  np.column_stack((mid[cut], hi[cut])).ravel())
    return passed


def certify_face(i, radius, eps, cost, far):
    facet = ROWS[i]
    nx, ny, c = facet
    assert c > F(5, 2)
    nr, nt = 64, 128
    ri, ti = np.indices((nr, nt)).reshape(2, -1)
    # Reflection preserves the plane and the monopole in native coordinates.
    if not ny:
        keep = ti >= nt // 2
        ri, ti = ri[keep], ti[keep]
    for depth in range(11):
        keep = wall.geometry(ri, ti, nr, nt, nx, ny).hi >= float(c)
        keep &= wall.START + (wall.END - wall.START) * ri / nr < float(far)
        # At a maximizing gauge point each other normalized projection is no larger.
        for a, b, cap in [(1, 0, ASPECT[0]), (-1, 0, ASPECT[1]),
                          (0, 1, ASPECT[2]), (0, -1, ASPECT[2])]:
            if (a, b) != (nx, ny):
                vals = wall.geometry(ri, ti, nr, nt, float(a*c-nx*cap), float(b*c-ny*cap))
                keep &= vals.lo <= 0
        ri, ti = ri[keep], ti[keep]
        failed = []
        for start in range(0, len(ri), 96):
            sl = slice(start, start+96)
            ok = excluded(radius, eps, cost, facet, ri[sl], ti[sl], nr, nt)
            failed.extend(start + np.flatnonzero(~ok))
        print(f"Face {i}, depth {depth}, {len(ri)} boxes, {len(failed)} open.", flush=True)
        if not failed:
            return
        if len(failed) > 18000:
            raise ValueError("wall boxes remained open")
        ri = 2*np.repeat(ri[failed], 4) + np.tile([0, 0, 1, 1], len(failed))
        ti = 2*np.repeat(ti[failed], 4) + np.tile([0, 1, 0, 1], len(failed))
        nr, nt = 2*nr, 2*nt
    raise ValueError("wall boxes remained open")


def physical_example():
    # The centered sound-soft disk has b_0=-J_0/H_0.
    j, y = trace.bessel_rows(F(12, 5), 1)[0]
    s = Iv(const(y[0]).lo, const(y[1]).hi) / Iv(const(j[0]).lo, const(j[1]).hi)
    modulus2 = 1 / (1 + s.sqr())
    fee = s * modulus2
    assert s.lo > 0 and modulus2.hi < const(EPS**2).lo and fee.hi < const(COST).lo
    print(f"Centered radius-2.4 disk: |b_0| <= {modulus2.sqrt().hi:.8f}, "
          f"s_0 |b_0|^2 <= {fee.hi:.8f}.")


def spectrum():
    width = ASPECT[0] + ASPECT[1]
    height = 2 * ASPECT[2]
    for m, n in [(3, 1), (1, 2)]:
        gap = trace.PI[0]**2 * ((m/width)**2 + (n/height)**2)
        print(f"Rectangle eigenvalue ({m},{n}) exceeds {float(gap):.7f} (rounded).")
        assert gap > 1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--face", type=int, choices=range(3))
    args = parser.parse_args()
    wall.verify_constants()
    physical_example()
    spectrum()
    far = far_guard(RADIUS, EPS, COST)
    for i in range(3) if args.face is None else [args.face]:
        certify_face(i, RADIUS, EPS, COST, far)
