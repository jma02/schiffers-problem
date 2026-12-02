"""Certify a homogeneous quartic SOS for the 2.24 physical monopole."""

import json
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
contact = import_module("230-projective-monopole")
DATA = json.loads(Path(__file__).with_name("232-quartic.json").read_text())
A = F(56, 25)
LOW, HIGH = F(127, 1024), F(129, 1024)
EPS = F(1, 512)
PANEL = 69
# Monomials are x^2, y^2, z^2, xy, xz, yz.
PRODUCTS = ((0, 1), (0, 2), (1, 2))
NULL_PAIRS = (
    ((0, 1), (3, 3)),
    ((0, 2), (4, 4)),
    ((1, 2), (5, 5)),
    ((0, 5), (3, 4)),
    ((1, 4), (3, 5)),
    ((2, 3), (4, 5)),
)
NORM = (1, 1, 1, 2, 2, 2)


@lru_cache(maxsize=1)
def bank():
    old = contact.old
    basic = contact.roof.lib.BASE_BANK(A, float(-old.panel(PANEL)[2]), 1)
    return contact.roof.lib.augment(A, tuple(v[:0] for v in basic), DATA["phase_rows"])


def endpoints(ri, ti, depth, mid, ends):
    old, jet, w = contact.old, contact.jet, contact.w
    nr, nt = 1 << depth, 2 << depth
    ri, ti = np.asarray(ri, int), np.asarray(ti, int)
    data, normals = old.data_at(PANEL, ri, ti, nr, nt, True)
    tails = old.tails(w, ri, nr, True)
    rows = bank()
    prepared = jet.prepare(rows, data)
    phases = len(DATA["phase_rows"])
    idx = np.repeat(np.arange(len(ri)), phases)
    row = np.tile(np.arange(phases), len(ri))
    co = np.concatenate(
        [contact.all_duals(prepared, j, float(mid)) for j in range(len(ri))]
    )
    center = w.jets.conj(rows[0][row]) * w.boxed(np.array(contact.CENTER))
    co[:, :, 0] += (
        co[:, :, 1] * center.re.mid()[:, None] + co[:, :, 2] * center.im.mid()[:, None]
    )
    raw = (*data[-1][:-2], normals[idx], 1)
    for rho in ends:
        assert F(float(rho)) == rho
        form = contact.form(
            rows,
            (*data[:-1], raw),
            tails,
            idx,
            row,
            co,
            center,
            np.full(len(row), float(rho)),
        )
        yield contact.physical(form, rows[0][row])


def lower_form(entries, position):
    """Weighted diagonal dominance supplies an exact lower matrix."""
    lo = [F(float(z.lo[position])) for z in entries]
    hi = [F(float(z.hi[position])) for z in entries]
    diag = [lo[i] for i in (0, 3, 5)]
    scale = (F(1), F(2, 5), F(2, 5))
    cross = []
    for k, (i, j) in zip((1, 2, 4), PRODUCTS):
        c = (lo[k] + hi[k]) / 2
        d = (hi[k] - lo[k]) / 2
        diag[i] -= d * scale[j] / scale[i]
        diag[j] -= d * scale[i] / scale[j]
        cross.append(2 * c)
    return [*diag, *cross]


def gram(forms, eps):
    K = [[F(0) for _ in range(6)] for _ in range(6)]
    for j, *vector in DATA["multipliers"]:
        u = [F(v, 2**16) for v in vector]
        g = [*(x * x for x in u), *(2 * u[i] * u[k] for i, k in PRODUCTS)]
        h = forms[j]
        for a in range(6):
            for b in range(a + 1):
                K[a][b] += (h[a] * g[b] + g[a] * h[b]) / 2
    for n, (source, target) in zip(DATA["gram_corrections"], NULL_PAIRS, strict=True):
        t = F(n, 2**20)
        a, b = source
        K[b][a] += t
        a, b = target
        K[b][a] -= 2 * t if a == b else t
    for i, weight in enumerate(NORM):
        K[i][i] -= eps * weight
    return K


def positive(K):
    for i in range(6):
        pivot = K[i][i]
        if pivot <= 0:
            return False
        for j in range(i + 1, 6):
            for k in range(i + 1, j + 1):
                K[j][k] -= K[j][i] * K[k][i] / pivot
    return True


def verify(depth, ri, ti, low, high, eps):
    assert low <= high and eps > 0
    for values in endpoints(ri, ti, depth, (low + high) / 2, (low, high)):
        for i in range(len(ri)):
            forms = [
                lower_form(values, i * len(DATA["phase_rows"]) + j)
                for j in range(len(DATA["phase_rows"]))
            ]
            if not positive(gram(forms, eps)):
                return False
    return True


def locate(depth, ir, it):
    old, w, jet = contact.old, contact.w, contact.jet
    nr, nt = 1 << depth, 2 << depth
    x = contact.TARGET
    y, slope, second = old.graph(x)
    rin = F(5, 2) + F(59 * ir, 2 * nr)
    rout = F(5, 2) + F(59 * (ir + 1), 2 * nr)
    assert rin**2 < x * x + y * y < rout**2
    for j, left in ((it, True), (it + 1, False)):
        sn, cs = w.wall.trig(w.wall.PI * jet.const(F(2 * j, nt) - 1))
        dot = cs * jet.const(x) + sn * jet.const(y)
        cross = cs * jet.const(y) - sn * jet.const(x)
        assert dot.lo > 0 and (cross.lo > 0 if left else cross.hi < 0)
    xx = old.ORDINARY.wall.geometry(np.array([ir]), np.array([it]), nr, nt, 1, 0)
    left, right = old.CUTS[PANEL : PANEL + 2]
    assert F(float(xx.lo[0])) >= left and F(float(xx.hi[0])) <= right
    assert LOW >= -second / (1 + slope * slope - second)


def verify_patch():
    depth, ir, it = 14, 864, 21582
    locate(depth, ir, it)
    n = 16
    rr, tt = np.indices((n, n)).reshape(2, -1)
    rr, tt = rr + n * ir, tt + n * it
    for k in range(0, len(rr), 32):
        assert verify(depth + 4, rr[k : k + 32], tt[k : k + 32], LOW, HIGH, EPS)
    print(f"All {n * n} spatial subboxes of (864, 21582) passed on [{LOW}, {HIGH}].")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--anchor",
        action="store_true",
        help="check one order-17 box containing the target",
    )
    args = parser.parse_args()
    contact.setup()
    if args.anchor:
        locate(17, 6917, 172656)
        assert verify(17, [6917], [172656], LOW, HIGH, EPS)
        print("The order-17 anchor box passed.")
    else:
        verify_patch()
    print(
        f"Seven phase rows certify a quartic SOS Rayleigh margin of {EPS} in centered coordinates."
    )
