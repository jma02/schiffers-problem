"""Certify a curved upper support from its variable normal and strict supporting curvature."""

import json
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
lib = import_module("216-shared-supports")
fit, poly, jet = lib.fit, lib.p, lib.m
Iv = lib.Iv
A = F(221, 100)
WIDTH = F(1)
LIFT = F(11, 512)
ORDINARY = poly.walls
PRE_OFFSETS = dict.fromkeys(range(19), 64)
PRE_OFFSETS.update({0: 112, 12: 80, 14: 112})


def original_rows():
    return [
        (u, v, h + F(fit.CHANGES.get(i, 0), 1024))
        for i, (u, v, h) in enumerate(fit.BASE)
    ]


TOP = [(u, c) for u, v, c in original_rows() if v and F(-3, 4) <= u <= F(3, 8)]
COARSE = [
    (u, v, h + F(PRE_OFFSETS[i], 1024))
    for i, (u, v, h) in enumerate(original_rows()[:-1])
]
GUARDS = poly.grid.reflected(COARSE)
# Right of -21/8, row 11 implies these slightly tighter rear bounds.
# The lines intersect at -45/16, and row 11 has the smaller positive slope.
TIGHTER_REAR_CAP = COARSE[12][2] - F(16, 1024)
u11, _, c11 = COARSE[11]
assert u11 > -1 and (c11 - TIGHTER_REAR_CAP) / (u11 + 1) == F(-45, 16) < F(-21, 8)
RIGHT_GUARDS = GUARDS + poly.grid.reflected([(-1, 1, TIGHTER_REAR_CAP)])
XL, XR = -COARSE[0][2], COARSE[14][2]


def top_line(x):
    u, c = min(TOP, key=lambda v: v[1] - v[0] * x)
    return c - u * x, -u


def breakpoints():
    knots = set()
    for u, c in TOP:
        for v, d in TOP:
            if u != v:
                x = (c - d) / (u - v)
                if c - u * x == top_line(x)[0]:
                    knots.add(x)
    return tuple(sorted(knots))


KNOTS = breakpoints()


def graph(x):
    l, r = x - WIDTH, x + WIDTH
    knots = [l, *[t for t in KNOTS if l < t < r], r]
    area = sum(
        (top_line(i)[0] + top_line(j)[0]) * (j - i) / 2 for i, j in pairwise(knots)
    )
    yl, ml = top_line(l)
    yr, mr = top_line(r)
    return area / (2 * WIDTH) + LIFT, (yr - yl) / (2 * WIDTH), (mr - ml) / (2 * WIDTH)


CUTS = sorted(
    {XL, XR}
    | {x + d for x in KNOTS for d in (-WIDTH, WIDTH) if XL < x + d < XR}
    | {F(i, 8) for i in range(-40, 50) if XL < F(i, 8) < XR}
)


@lru_cache(maxsize=128)
def panel(i):
    l, r = CUTS[i : i + 2]
    x0 = (l + r) / 2
    y0, sl, curv = graph(x0)
    assert curv <= 0
    assert graph(l)[0] == y0 + sl * (l - x0) + curv * (l - x0) ** 2 / 2
    assert graph(r)[0] == y0 + sl * (r - x0) + curv * (r - x0) ** 2 / 2
    nl, nr = -(sl + curv * (l - x0)), -(sl + curv * (r - x0))
    maxu = max(abs(nl), abs(nr))
    # The supporting half-plane is in the unbounded common exterior.
    cap = min(graph(l)[0], graph(r)[0]) + min(x * u for x in (l, r) for u in (nl, nr))
    assert cap > 0 and cap * cap > F(25, 4) * (1 + maxu * maxu)
    s = -curv / (1 + maxu * maxu)
    rho = (s / (1 + s) * 2**18).__floor__() / 2**18
    return x0, y0, sl, curv, maxu, rho


def abscissa(i, ri, ti, nr, nt):
    l, r = CUTS[i : i + 2]
    x = ORDINARY.wall.geometry(ri, ti, nr, nt, 1, 0)
    a = np.maximum(x.lo, jet.const(l).lo)
    b = np.minimum(x.hi, jet.const(r).hi)
    return Iv(a, np.maximum(a, b)), a <= b


def data_at(i, ri, ti, nr, nt, conditional):
    xm, _, sl, second, maxu, _ = panel(i)
    x, _ = abscissa(i, ri, ti, nr, nt)
    nv = -jet.const(sl) - jet.const(second) * (x - jet.const(xm))
    nominal = float(-sl)
    w = jet.w if conditional else ORDINARY
    radius = jet.const(maxu)
    growth = [Iv(1), 2 * (1 + radius), 4 * (1 + radius.sqr()), 2 * (1 + radius)]
    if conditional:
        R, B, C, inc, _, raw = w.symbols(ri, ti, nr, nt, nominal, 1)
        base, delta, cn, sn, _, _, r, plane, _, _ = raw
        cs, st = cn[:, 1], sn[:, 1]
        raw = (base, delta, cn, sn, cs - nv * st, -st - nv * cs, r, plane, nv, 1)
        return (R, B, C, inc, growth, raw), nv
    E, O, angles, _, inc, (radial, _, _, r, plane, _, _) = w.jets.jets(
        ri, ti, nr, nt, nominal, 1
    )
    cs, st = angles[1]
    return (
        E,
        O,
        angles,
        growth,
        inc,
        (radial, cs - nv * st, -st - nv * cs, r, plane, nv, 1),
    )


def tails(w, ri, nr, conditional):
    anchors = tuple(F(i, 8) for i in range(20, 33)) + tuple(map(F, (5, 6, 8, 12, 16)))
    lower = 2.5 + 29.5 * ri / nr
    ix = np.searchsorted(list(map(float, anchors)), lower, side="right") - 1
    used, inv = np.unique(ix, return_inverse=True)
    tables = [w.jets.tail_table(A, anchors[j]) for j in used]
    keys = ((1, 2), (2, 4), (0, 0)) if conditional else tables[0]
    return {k: w.wall.choice([t[k] for t in tables], inv) for k in keys}


@lru_cache(maxsize=128)
def rows_for(i):
    xm, _, sl, _, _, _ = panel(i)
    # Different multiplier sets at different abscissas are permitted.
    entries = json.loads(Path(__file__).with_name("216-graph-weights.json").read_text())
    nearest = sorted(entries, key=lambda item: abs(float(item) - float(xm)))[:3]
    choices = list(dict.fromkeys(tuple(v) for x in nearest for v in entries[x]))
    return lib.augment(A, lib.BASE_BANK(A, float(-sl), 1), choices)


def conditional_pass(i, ri, ti, nr, nt):
    w = jet.w
    bank = rows_for(i)
    estimates = tails(w, ri, nr, True)
    data, normals = data_at(i, ri, ti, nr, nt, True)
    prepared = jet.prepare(bank, data)
    start = panel(i)[-1]
    idx = np.arange(len(ri))
    lo = np.full(len(idx), start)
    hi = np.ones(len(idx))
    passed = np.ones(len(idx), bool)

    def endpoint(jj, row, co, center, rho):
        raw = (*data[-1][:-2], normals[jj], 1)
        return jet.endpoint(
            bank, (*data[:-1], raw), estimates, jj, row, co, center, rho
        )

    for depth in range(11):
        if not len(idx):
            break
        divide = []
        for j in range(0, len(idx), 128):
            chunk = slice(j, j + 128)
            ii = idx[chunk]
            low = lo[chunk]
            high = hi[chunk]
            mid = (low + high) * 0.5
            remaining = np.arange(len(ii))
            ranks = 4 if nr >= 64 << 8 else 1
            for rank in range(ranks):
                if not len(remaining):
                    break
                ix = ii[remaining]
                row, co, center = jet.witness(prepared, ix, mid[remaining], rank)
                ok = endpoint(ix, row, co, center, low[remaining]) & endpoint(
                    ix, row, co, center, high[remaining]
                )
                bad = np.flatnonzero(~ok)
                if depth < 10 and len(bad):
                    midok = endpoint(
                        ix[bad], row[bad], co[bad], center[bad], mid[remaining[bad]]
                    )
                    divide.extend(j + remaining[bad[midok]])
                    bad = bad[~midok]
                remaining = remaining[bad]
            passed[ii[remaining]] = False
        z = np.array(divide, int)
        z = z[passed[idx[z]]]
        mid = (lo[z] + hi[z]) * 0.5
        idx = np.repeat(idx[z], 2)
        lo = np.column_stack([lo[z], mid]).ravel()
        hi = np.column_stack([mid, hi[z]]).ravel()
    return passed


def certify_panel(i):
    xm, y0, sl, second, _, _ = panel(i)
    scalar, _ = ORDINARY.trace.trace_data(
        A, ORDINARY.jets.LAM, F(5, 2), ORDINARY.wall.ORDER
    )
    nr, nt = 64, 128
    ri, ti = np.indices((nr, nt)).reshape(2, -1)
    for depth in range(15):
        x, valid = abscissa(i, ri, ti, nr, nt)
        dx = x - jet.const(xm)
        low = jet.const(y0) + jet.const(sl) * dx + jet.const(second / 2) * dx.sqr()
        valid &= ORDINARY.wall.geometry(ri, ti, nr, nt, 0, 1).hi >= low.lo
        guards = RIGHT_GUARDS if CUTS[i] > F(-21, 8) else GUARDS
        for u, v, c in guards:
            valid &= ORDINARY.wall.geometry(
                ri, ti, nr, nt, float(u), float(v)
            ).lo < float(c)
        ri, ti = ri[valid], ti[valid]
        bad = []
        assert len(ri) < 800000
        for j in range(0, len(ri), 256):
            rr, tt = ri[j : j + 256], ti[j : j + 256]
            if depth < 3:
                ix = np.arange(len(rr))
            else:
                data = data_at(i, rr, tt, nr, nt, False)
                ix = np.flatnonzero(
                    ~ORDINARY.jets.certify_joint(
                        scalar, tails(ORDINARY, rr, nr, False), data
                    )
                )
            if depth >= 5 and len(ix):
                ix = ix[~conditional_pass(i, rr[ix], tt[ix], nr, nt)]
            bad.extend(j + ix)
        print(
            f"Panel {i} level {depth}, {len(ri)} boxes, {len(bad)} unresolved",
            flush=True,
        )
        if not bad:
            return
        ri = 2 * np.repeat(ri[bad], 4) + np.tile([0, 0, 1, 1], len(bad))
        ti = 2 * np.repeat(ti[bad], 4) + np.tile([0, 1, 0, 1], len(bad))
        nr *= 2
        nt *= 2
    raise ValueError("unresolved curved supporting contacts")


def tangent_rows():
    rows = []
    for step in range(-10, 13):
        x = F(step, 2)
        y, slope, _ = graph(x)
        row = (-slope, F(1), y - slope * x)
        if row not in rows:
            rows.append(row)
    return rows


def spectrum():
    counts, cells = poly.spectrum.count(COARSE + tangent_rows(), F(1, 24))
    assert (counts, cells) == ([2, 0], 16874)
    print(f"{cells} upper cut cells, even and odd counts bounded by {counts}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--row", type=int, choices=range(len(COARSE)))
    mode.add_argument("--panel", type=int, choices=range(len(CUTS) - 1))
    mode.add_argument("--coarse", action="store_true")
    mode.add_argument("--spectrum", action="store_true")
    parser.add_argument("--strip", type=int)
    parser.add_argument("--part", type=int)
    args = parser.parse_args()
    if args.part is not None and args.strip is None:
        parser.error("--part requires --strip")
    if args.strip is not None and args.row is None:
        parser.error("--strip requires --row")
    lib.configure(A, PRE_OFFSETS)
    assert list(poly.FACETS) == COARSE
    ORDINARY.wall.verify_constants()
    if args.coarse:
        lib.certify_coarse()
    elif args.spectrum:
        spectrum()
    elif args.row is not None:
        lib.certify_row(args.row, args.strip, args.part)
    else:
        if args.panel is None:
            lib.certify_coarse()
            for row in range(len(COARSE)):
                lib.certify_row(row)
        for i in range(len(CUTS) - 1) if args.panel is None else (args.panel,):
            certify_panel(i)
        if args.panel is None:
            spectrum()
            print(
                f"Certified one-wave native-disk uniqueness for kR <= {A}.", flush=True
            )
