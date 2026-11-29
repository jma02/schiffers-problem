"""Certified secant separation on the two inward-face models' compact parameter annulus."""

from fractions import Fraction
from math import factorial
from pathlib import Path
import json

import numpy as np
from counterexample_exponential_center_bounds import (
    add,
    cadd,
    cbox,
    cc,
    conj,
    enclosure,
    iv,
    neg,
    num,
    prod,
    times,
)
from counterexample_inward_nodes_reciprocal import frontier_cap

NR, NT = 256, 512
HALFWIDTH = num(9) / 8
H = 0.0076  # upper bound on Euclidean half diagonal in log parameters


def up(x):
    return np.nextafter(x, np.inf)


def additive(x, y):
    return up(x + y)


def positive_prod(x, y):
    return up(x * y)


def cosh(x):
    return (iv.exp(x) + iv.exp(-x)) / 2


def expupper(x):
    # e^x <= (1-x/1024)^(-1024), also for negative x.
    lower = np.nextafter(1 - x / 1024, -np.inf)
    assert np.min(lower) > 0
    v = up(1 / lower)
    for _ in range(10):
        v = up(v * v)
    return v


def complex_central_fields():
    p = Path(__file__).with_name("counterexample_exponential_center_trials.json")
    a, b, c, d = [num(x) for x in json.loads(p.read_text(), parse_float=str)["params"]]
    c += num(["-2e-17", "2e-17"])
    d += num(["-2e-17", "2e-17"])
    positive = {
        1: cc(c, -d) / 2,
        2: -3 * cc(a, -b) / 2,
        3: cc("-.04"),
        4: -num(".0525") * cc(1, 1) / iv.sqrt(2),
    }
    q = {**positive, **{-m: cc(x.real, -x.imag) for m, x in positive.items()}}
    R = num("3.1")
    x = [HALFWIDTH * (num(2 * i + 1) / NR - 1) for i in range(NR)]
    assert iv.exp(HALFWIDTH) < R
    scale = sum(abs(co).b * (R**m + R**-m) for m, co in positive.items())
    cutoff = 40
    tail = R * iv.exp(scale) * scale ** (cutoff + 1) / factorial(cutoff + 1)
    assert tail < num("1e-11")
    rho = {0: cc(1)}
    term = {0: cc(1)}
    for j in range(1, cutoff + 1):
        nxt = {}
        for m, u in term.items():
            for n, v in q.items():
                nxt[m + n] = nxt.get(m + n, 0) + u * v
        term = nxt
        for m, u in term.items():
            rho[m] = rho.get(m, 0) + u / factorial(j)
    coef = {m + 1: u / (m + 1) for m, u in rho.items() if abs(m) != 1}
    phases = [cc(iv.cos(j * iv.pi / NT), iv.sin(j * iv.pi / NT)) for j in range(2 * NT)]
    flags = tuple(tuple(np.zeros((NR, NT)) for _ in range(2)) for _ in range(2))
    # Angular cell j is centered at (2j+1)pi/NT.
    for m, co in coef.items():
        ca = cbox(co * phases[m % (2 * NT)])
        for i, t in enumerate(x):
            ar = enclosure(iv.exp(m * t))
            assert ar[0] > 0
            for part in range(2):
                lo, hi = ca[part]
                flags[part][0][i, m % NT] = np.nextafter(
                    min(lo * ar[0], lo * ar[1]), -np.inf
                )
                flags[part][1][i, m % NT] = np.nextafter(
                    max(hi * ar[0], hi * ar[1]), np.inf
                )
    nbits = NT.bit_length() - 1
    perm = np.array([int(format(i, "0%db" % nbits)[::-1], 2) for i in range(NT)])
    flags = tuple(tuple(v[:, perm] for v in part) for part in flags)
    for b in range(1, nbits + 1):
        size = 1 << b
        phase = [cbox(phases[(2 * NT // size) * j]) for j in range(size // 2)]
        rot = tuple(
            tuple(np.array([v[k][i] for v in phase]) for i in range(2))
            for k in range(2)
        )
        sh = tuple(tuple(v.reshape(NR, -1, size) for v in part) for part in flags)
        low = tuple(tuple(v[:, :, : size // 2] for v in part) for part in sh)
        high = tuple(tuple(v[:, :, size // 2 :] for v in part) for part in sh)
        y = times(rot, high)
        s = cadd(low, y)
        d = cadd(low, (neg(y[0]), neg(y[1])))
        flags = tuple(
            tuple(
                np.concatenate([s[k][i], d[k][i]], axis=2).reshape(NR, NT)
                for i in range(2)
            )
            for k in range(2)
        )
    err = enclosure(num([-1, 1]) * tail)
    z = tuple(add(pt, err) for pt in flags)
    w = conj(tuple(tuple(v[::-1] for v in pt) for pt in z))
    return z, w, positive, x, phases


def metrics(a, x, phases):
    j = np.arange(NT)
    th0 = np.asarray([2 * i + 1 for i in j])
    r = np.array([enclosure(iv.exp(v))[1] for v in x])[:, None]
    e2 = np.array([enclosure(iv.exp(-2 * v)) for v in x])
    Hiv = iv.sqrt((HALFWIDTH / NR) ** 2 + (iv.pi / NT) ** 2)
    assert Hiv < num(str(H))
    M = np.zeros((NR, 1))
    g = np.zeros((NR, NT))
    gpath = np.zeros_like(g)
    M[:] = 1
    # The coefficient enlargements cover the exact control circle and its disk.
    for m, c in a.items():
        vals = [enclosure((c * phases[(m * n) % (2 * NT)]).real) for n in th0]
        sumr = np.array([enclosure(2 * cosh(m * v)) for v in x])
        term = prod(
            (np.array([t[0] for t in vals]), np.array([t[1] for t in vals])),
            (sumr[:, 0, None], sumr[:, 1, None]),
        )[1]
        g = additive(g, term)
        gpath = additive(gpath, np.maximum(term, 0))
        cextra = (
            num("1e-6") * num("1.5")
            if m == 2
            else (num(".108e-6") if m == 1 else num(0))
        )
        local = np.array(
            [
                enclosure((abs(c).b + cextra) * m * 2 * cosh(m * (abs(v) + Hiv)))[1]
                for v in x
            ]
        )[:, None]
        M = additive(M, local)
    # For all r between 1 and the center of a radial column, the positive
    # contributions of Re q are bounded by gpath; radial supports vary by delta.
    rmax = np.array([enclosure(iv.exp(abs(v)))[1] for v in x])[:, None]
    delta = np.array(
        [
            enclosure(num("1e-6") * (3 * cosh(2 * v) + num(".216") * cosh(v)))[1]
            for v in x
        ]
    )[:, None]
    pref = positive_prod(delta, expupper(additive(gpath, delta)))
    ebig = additive(4e-6, positive_prod(up(rmax - 1), pref))
    elittle = additive(
        4e-6, positive_prod(up(1 - np.nextafter(1 / rmax, -np.inf)), pref)
    )
    ez = np.where(np.arange(NR)[:, None] >= NR // 2, ebig, elittle)
    ew = np.where(np.arange(NR)[:, None] >= NR // 2, elittle, ebig)
    gz = positive_prod(
        H, positive_prod(r, expupper(additive(additive(g, delta), positive_prod(H, M))))
    )
    gw = positive_prod(gz, e2[:, 1, None])
    caps = np.array(
        [
            enclosure(frontier_cap(Fraction(360 * j, NT), Fraction(360 * (j + 1), NT)))[
                1
            ]
            for j in range(NT)
        ]
    )
    ir = np.array(
        [enclosure(iv.exp(max(num(0), abs(v) - HALFWIDTH / NR)))[0] for v in x]
    )
    active = ir[:, None] <= caps[None, :]
    return ez, ew, gz, gw, M, active


def coordbox(z, w, ez, ew, gz, gw):
    fields = []
    for q, e, rad in ((z, ez, gz), (w, ew, gw)):
        fields.extend(add(v, (-additive(e, rad), additive(e, rad))) for v in q)
    return np.stack([p[0] for p in fields], axis=-1), np.stack(
        [p[1] for p in fields], axis=-1
    )


def hierarchy(lo, hi, active, M):
    # The integer parameter ranges are half-open grid-index intervals; their
    # closed endpoints are used for the local univalence and box tests.
    ix, iy = np.indices((NR, NT))
    p = np.stack((ix, ix + 1, iy, iy + 1), axis=-1)
    levels = []
    lim = np.broadcast_to(M, (NR, NT)).copy()
    while True:
        nr, nt = active.shape
        level = [
            lo.reshape(-1, 4),
            hi.reshape(-1, 4),
            active.ravel(),
            lim.ravel(),
            p.reshape(-1, 4),
            None,
        ]
        levels.append(level)
        if (nr, nt) == (1, 1):
            break
        axis = 1 if nt > nr else 0

        def view(arr, first):
            return np.take(arr, np.arange(first, (nr, nt)[axis], 2), axis=axis)

        ids = np.arange(nr * nt).reshape(nr, nt)
        children = np.stack([view(ids, 0), view(ids, 1)], axis=-1).reshape(-1, 2)
        level[-1] = children
        lo = np.minimum(view(lo, 0), view(lo, 1))
        hi = np.maximum(view(hi, 0), view(hi, 1))
        active = view(active, 0) | view(active, 1)
        lim = np.maximum(view(lim, 0), view(lim, 1))
        p = np.stack(
            [
                np.minimum(view(p[:, :, 0], 0), view(p[:, :, 0], 1)),
                np.maximum(view(p[:, :, 1], 0), view(p[:, :, 1], 1)),
                np.minimum(view(p[:, :, 2], 0), view(p[:, :, 2], 1)),
                np.maximum(view(p[:, :, 3], 0), view(p[:, :, 3], 1)),
            ],
            axis=-1,
        )
    return levels


def separated_secants():
    z, w, a, x, phases = complex_central_fields()
    ez, ew, gz, gw, M, active = metrics(a, x, phases)
    lo, hi = coordbox(z, w, ez, ew, gz, gw)
    levels = hierarchy(lo, hi, active, M)
    left = right = np.array([0], int)
    visited = 0
    local = 0
    separated = 0
    for h in range(len(levels) - 1, -1, -1):
        lo, hi, valid, mm, p, _ = levels[h]
        visited += len(left)
        good = valid[left] & valid[right]
        good &= np.all((lo[left] <= hi[right]) & (lo[right] <= hi[left]), axis=1)
        separated += len(left) - np.count_nonzero(good)
        left, right = left[good], right[good]
        pi, pj = p[left], p[right]
        dx = np.maximum(pi[:, 1] - pj[:, 0], pj[:, 1] - pi[:, 0]) * (2.25 / NR)
        dy2 = abs(pi[:, 2] + pi[:, 3] - pj[:, 2] - pj[:, 3])
        dy2 = (
            np.minimum(dy2, 2 * NT - dy2)
            + (pi[:, 3] - pi[:, 2])
            + (pj[:, 3] - pj[:, 2])
        )
        dy = dy2 * (3.142 / NT)
        # The analytic threshold is actually pi; a 0.01 margin covers
        # the finite IEEE products/sums here (all operands <= 2000).
        keep = (dx * dx + dy * dy) * np.maximum(mm[left], mm[right]) ** 2 >= 3.13**2
        local += len(left) - np.count_nonzero(keep)
        left, right = left[keep], right[keep]
        if h == 0:
            break
        ch = levels[h - 1][-1]
        left_children, right_children = ch[left], ch[right]
        diff = left != right
        left = np.r_[
            left_children[:, 0],
            left_children[:, 0],
            left_children[:, 1],
            left_children[diff, 1],
        ]
        right = np.r_[
            right_children[:, 0],
            right_children[:, 1],
            right_children[:, 1],
            right_children[diff, 0],
        ]
    print("Closed active parameter cells:", np.count_nonzero(active))
    print(
        "Node pairs visited, disjoint/inactive, locally univalent:",
        visited,
        separated,
        local,
    )
    print("Unresolved parameter-cell pairs:", len(left))
    assert len(left) == 0


if __name__ == "__main__":
    separated_secants()
