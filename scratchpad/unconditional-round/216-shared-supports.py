"""Verify fitted supporting lines using additional optical and trace-energy multipliers."""

import json
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
fit = import_module("208-fitted-polygon")
p, m = fit.polygon, fit.conditional
Iv, Cx = m.Iv, m.Cx
BASE_BANK = m.bank
RADIUS = F(881, 400)
CHANGES = {0: 16, 2: 3, 4: 2, 6: 2, 7: 3, 13: 2, 14: 8, 16: 4}
BEVELS = [(-1.25, 1, 5.98046875), (1.5, 1, 10.279296875), (3, 1, 18.255859375)]


def combine(old, new):
    if isinstance(old, Cx):
        return Cx(combine(old.re, new.re), combine(old.im, new.im))
    return Iv(np.concatenate((old.lo, new.lo)), np.concatenate((old.hi, new.hi)))


@lru_cache(maxsize=64)
def bank(a, nx, ny):
    base = BASE_BANK(a, nx, ny)
    source = Path(__file__).with_name("216-weights.json")
    rows = json.loads(source.read_text()).get(f"{nx:g},{ny:g}", ())
    if a == F(221, 100):
        more = json.loads(Path(__file__).with_name("216-pre-weights.json").read_text())
        rows = list(rows) + more.get(f"{nx:g},{ny:g}", [])
    return augment(a, base, rows)


def augment(a, base, rows):
    w = m.w
    if not rows:
        return base
    lnum, enum, knum = np.asarray(rows, dtype=float).T
    lam, eta, angle = Iv(lnum / 32), Iv(enum / 256), Iv(knum / 16)
    assert np.all(lam.lo >= 1) and np.all(eta.lo >= 0) and np.all(eta.hi < 1)
    bessel = w.trace.bessel_rows(a, w.wall.ORDER)
    assert all(jl > 0 for (jl, _), _ in bessel)
    assert bessel[-1][1][1] < bessel[-2][1][0] < 0 and 2 * w.wall.ORDER / a > 2
    s = w.pack(
        [
            Iv(m.const(yl).lo, m.const(yh).hi) / Iv(m.const(jl).lo, m.const(jh).hi)
            for (jl, jh), (yl, yh) in bessel
        ]
    )
    aa = lam[:, None] - (1 + eta[:, None]) * s
    bb = lam[:, None] - (1 - eta[:, None]) * s
    ah, bh = aa[:, 1:], bb[:, 1:]
    det = ah * bh - eta[:, None].sqr()
    assert np.all(ah.lo > 0) and np.all(det.lo > 0)
    u, v, z = bh / det, eta[:, None] / det, ah / det
    sn, cs = w.wall.trig(w.wall.PI * (angle / 16))
    phase = Cx(cs, sn)
    drive = phase[:, None] * w.boxed(1j ** np.arange(w.wall.ORDER + 1))
    lx = (drive.re * lam[:, None] - drive.im * (1 + eta[:, None])) * 0.5
    ly = (drive.im * lam[:, None] + drive.re * (1 - eta[:, None])) * 0.5
    X, Y = lx[:, 1:], ly[:, 1:]
    mx, my = -(u * X + v * Y), -(v * X + z * Y)
    mu = Cx(mx, my) * w.jets.conj(phase)[:, None] * 2
    budget = w.signed_sum(u * X.sqr() + 2 * v * X * Y + z * Y.sqr()) * 2
    newer = (
        w.jets.conj(phase),
        lx,
        ly,
        (2 / ah).sqrt(),
        (2 * z).sqrt(),
        eta[:, None] / ah,
        aa[:, 0],
        bb[:, 0],
        -eta,
        1 / (1 - eta),
        (lam + 1 + eta) * 0.5,
        mu,
        budget,
    )
    return tuple(combine(o, n) for o, n in zip(base, newer))


def configure(a=RADIUS, changes=None):
    fit.configure()
    fit.RADIUS = p.RADIUS = a
    cfg = CHANGES if changes is None else changes
    rows = [
        (x, y, h + F(cfg.get(i, 0), 1024))
        for i, (x, y, h) in enumerate(p.FACETS + [p.TRIM])
    ]
    p.FACETS, p.TRIM = rows[:-1], rows[-1]
    p.cone_edges.cache_clear()
    m.bank = bank
    m.bank.cache_clear()


def certify_coarse():
    # These two published certificates cover all OUTER inequalities, including
    # the stronger rear axial inequality at 2.27. Both include the r=32 guard.
    p.outer.certify()
    p.outer.rectangle()


def certify_row(index, strip=None, part=None):
    strips = p.strip_guards(index)
    for k in range(len(strips)) if strip is None else (strip,):
        if (index, k) != (17, 6):
            fit.certify_row(index, k, part)
            continue
        for n in range(16) if part is None else (part,):
            if not 0 <= n < 16:
                raise ValueError("part outside this strip")
            lo = F(21, 4) + F(n, 64)
            hi = lo + F(1, 64)
            guards = (
                p.OUTER
                + p.cone_edges(index)
                + strips[k]
                + [(-1, 0, p.dyadic(-lo + p.PAD)), (1, 0, p.dyadic(hi + p.PAD))]
            )
            m.certify_support(fit.RADIUS, tuple(map(p.dyadic, p.FACETS[index])), guards)


def bevel(index):
    m.certify_support(RADIUS, BEVELS[index], p.grid.reflected(p.FACETS + [p.TRIM]))


def spectrum():
    rows = p.FACETS + [p.TRIM] + [tuple(map(F, row)) for row in BEVELS]
    counts, cells = p.spectrum.count(rows, F(1, 44))
    assert (counts, cells) == ([2, 0], 55138)
    print(f"{cells} upper cut cells, even and odd counts bounded by {counts}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--row", type=int, choices=range(18))
    group.add_argument("--coarse", action="store_true")
    group.add_argument("--trim", action="store_true")
    group.add_argument("--bevel", type=int, choices=range(len(BEVELS)))
    group.add_argument("--spectrum", action="store_true")
    parser.add_argument("--strip", type=int)
    parser.add_argument("--part", type=int)
    args = parser.parse_args()
    if args.part is not None and args.strip is None:
        parser.error("--part requires --strip")
    if args.strip is not None and args.row is None:
        parser.error("--strip requires --row")
    configure()
    p.walls.wall.verify_constants()
    if args.coarse:
        certify_coarse()
    elif args.spectrum:
        spectrum()
    elif args.trim:
        m.certify_trim(RADIUS)
    elif args.bevel is not None:
        bevel(args.bevel)
    elif args.row is not None:
        certify_row(args.row, args.strip, args.part)
    else:
        certify_coarse()
        for i in range(18):
            certify_row(i)
        m.certify_trim(RADIUS)
        for i in range(len(BEVELS)):
            bevel(i)
        spectrum()
        print(
            f"Certified one-wave native-disk uniqueness for kR <= {RADIUS}.", flush=True
        )
