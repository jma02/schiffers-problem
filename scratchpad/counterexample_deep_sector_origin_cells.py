"""Conservative cell graph for the nine complexified central-wall roots.

Use --verify to replay the separating frontier with high-precision interval arithmetic.
Physical owner geometry is the two-sector record beside this file.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import ndimage
from counterexample_offset_open_rings import protected_layout, radial, sector_angles
from counterexample_protected_sector_shape_control import basis

RECORD = Path(__file__).with_name("counterexample_deep_sector_candidate.json")
LAYOUT = protected_layout(1.8, 21, 0.21)
PAD = 3e-9


def cut(r, lo, width):
    x = np.clip((r - lo) / width, 0, 1)
    return (1 - x) ** 4 * (1 + 4 * x + 10 * x * x + 20 * x**3)


def positive_cells(q, eps, record):
    """An inequality per cell, with deliberate slack before interval replay."""
    rr = abs(q)
    rlo = rr - eps
    rhi = rr + eps
    ang = np.angle(q)
    err = np.arcsin(np.minimum(1, eps / np.maximum(rr, 1e-80))) + PAD
    code = np.zeros(q.shape, dtype=np.int8)
    for ix, row in enumerate(LAYOUT):
        slot, center, width, hold, end_slot, end_half, outer_slot, outer_half = row
        valid = (code == 0) & (rlo >= 2.12 + PAD) & (rhi < 21 - PAD)
        # The two angular transitions have disjoint support.
        a, h = sector_angles(
            rlo, slot, hold, end_slot, end_half, outer_slot, outer_half
        )
        b, j = sector_angles(
            rhi, slot, hold, end_slot, end_half, outer_slot, outer_half
        )
        ac = (a + b) / 2
        delta = abs(np.angle(-np.exp(1j * (ang - ac)))) + abs(a - b) / 2 + err
        radmax = np.maximum(abs(rlo - center), abs(rhi - center)) / width
        margin = radmax**24 + (delta / np.minimum(h, j)) ** 24
        # If a cell crosses the intermediate plateau, bound with both
        # monotone pieces separately or omit this sufficient test.
        valid &= ~((rlo < 7) & (rhi > 10.84))
        code[valid & (margin < 1 - PAD)] = 1 + ix
        valid = (code == 0) & (rlo > 0.95) & (rhi < 3.4 - PAD)
        ind = np.flatnonzero(valid)
        if not len(ind):
            continue
        r = rlo.ravel()[ind]
        s = rhi.ravel()[ind]
        hc = cut(r, 1.11, 0.55)
        hd = cut(s, 1.11, 0.55)
        hnew = np.deg2rad([20, 160][ix]) - 0.21
        center = np.deg2rad([60, 240][ix])
        d = np.angle(np.exp(1j * (ang.ravel()[ind] - center)))
        e = err.ravel()[ind]
        bound = np.minimum((1 - hc) * hold + hc * hnew, (1 - hd) * hold + hd * hnew)
        incl = abs(d) + e < bound - PAD
        if not incl.any():
            continue
        r, s, hc, hd, d, e, ind = (v[incl] for v in (r, s, hc, hd, d, e, ind))

        def inverse(v, h):
            a = -np.ones_like(v)
            b = -a
            for _ in range(21):
                y = (a + b) / 2
                good = (1 - h) * hold * y + h * hnew * np.tanh(2 * y) / np.tanh(2) <= v
                a = np.where(good, y, a)
                b = np.where(good, b, y)
            return a, b

        lo = np.minimum(inverse(d - e, hc)[0], inverse(d - e, hd)[0]) - PAD
        hi = np.maximum(inverse(d + e, hc)[1], inverse(d + e, hd)[1]) + PAD
        ymax = np.maximum(abs(lo), abs(hi))
        r0 = 11.4 - 9.6 * (1 - ymax**24) ** (1 / 24)
        aa = center + hnew * np.tanh(2 * lo) / np.tanh(2)
        bb = center + hnew * np.tanh(2 * hi) / np.tanh(2)
        t = (aa + bb) / 2
        dt = (bb - aa) / 2
        co = np.minimum(1, np.cos(9 * t) + 9 * dt + PAD)
        x = np.asarray(record["x"])
        dg = (len(x) - 1) // 2
        S = (
            basis(t, dg) @ x
            + dt * sum(np.arange(1, dg + 1) * (abs(x[1 : dg + 1]) + abs(x[dg + 1 :])))
            + PAD
        )
        E = np.exp(np.minimum(0, 2 * S / 0.4515))
        ub = np.where(S < 0, 0.065 * 0.738 * (E - 1) / (0.065 + 0.838 * E), 0.065)
        W = np.exp(-record["nose"] * (1 + co))
        target = 1 + 0.05 * co + record.get("tips", 0.004) - 1.8
        f = np.maximum((1 - W) * ub + W * target, target)
        tip = r0 + np.where(f < 0, cut(r0, 1.93, 0.19) * f, f)
        code.ravel()[ind[r > tip + PAD]] = 3 + ix
    return code


def grid(n, record):
    nt = 5 * n
    ds = np.log(1.8) / n
    da = 2 * np.pi / nt
    angle = (np.arange(nt) + 0.5) * da
    codes = np.zeros((n, nt), np.int8)
    for row in range(0, n, 12):
        s = (np.arange(row, min(row + 12, n)) + 0.5)[:, None] * ds
        t = np.exp(s + 1j * angle)
        rr = radial(t)
        dz = (
            np.exp(s + ds / 2)
            + 0.025 * (10 * np.exp(10 * (s + ds / 2)) + 8 * np.exp(-8 * (s - ds / 2)))
        ) * np.hypot(ds / 2, da / 2) + PAD
        dw = (
            np.exp(-s + ds / 2)
            + 0.025 * (8 * np.exp(8 * (s + ds / 2)) + 10 * np.exp(-10 * (s - ds / 2)))
        ) * np.hypot(ds / 2, da / 2) + PAD
        a = positive_cells(t * rr, dz, record)
        b = positive_cells(np.conj(rr / t), dw, record)
        codes[row : row + len(s)] = np.where(a, a, np.where(b, b + 4, 0))
    return codes


def test(codes):
    n, nt = codes.shape
    lab, _ = ndimage.label(np.tile(codes == 0, (1, 3)), structure=np.ones((3, 3)))
    mask = lab[:, nt : 2 * nt] == lab[0, nt]
    i = int(n * np.arccosh(20) / (9 * np.log(1.8)))
    js = np.floor(nt * (np.arange(20, 360, 40) / 360)).astype(int)
    near = ndimage.maximum_filter(
        mask.astype(np.uint8), size=(3, 3), mode=("nearest", "wrap")
    ).astype(bool)
    front = np.argwhere(near & ~mask)
    assert np.all(codes[front[:, 0], front[:, 1]])
    print(
        "grid",
        n,
        nt,
        "reachable roots",
        mask[i, js].tolist(),
        "frontier",
        len(front),
        "outer accessible",
        mask[-1].any(),
        flush=True,
    )
    return mask, front


def replay(codes, front, record):
    """Prove the inclusion of each frontier cell using mpmath's interval context."""
    from functools import lru_cache
    import math
    from mpmath import iv

    iv.dps = 27
    number = iv.mpf

    def interval(a, b):
        return number([a.a, b.b])

    def upper(a):
        return a.b

    def lower(a):
        return a.a

    def point(x):
        return number(str(x))

    def capcut(r, lo, width):
        if r <= lo:
            return number(1)
        if r >= lo + width:
            return number(0)
        p = (r - lo) / width
        return (1 - p) ** 4 * (1 + 4 * p + 10 * p**2 + 20 * p**3)

    def tanh(x):
        e = iv.exp(2 * x)
        return (e - 1) / (e + 1)

    th2 = tanh(number(2))
    deg = iv.pi / 180
    cf = [point(a) for a in record["x"]]
    order = (len(cf) - 1) // 2
    n, nt = codes.shape
    ds = iv.log(number("1.8")) / n
    da = 2 * iv.pi / nt
    dxy = iv.sqrt((ds / 2) ** 2 + (da / 2) ** 2)

    @lru_cache(None)
    def radius_factors(i, side):
        s = (2 * i + 1) * ds / 2
        m = (1, 10, -8) if side == 0 else (-1, 8, -10)
        factors = [iv.exp(k * s) for k in m]
        eps = (
            sum(
                (number(1) if j == 0 else number(".025"))
                * abs(k)
                * iv.exp(k * s + abs(k) * ds / 2)
                for j, k in enumerate(m)
            )
            * dxy
        )
        return factors, eps

    @lru_cache(None)
    def angle_factors(j, side):
        a = (2 * j + 1) * da / 2
        m = (1, 10, -8) if side == 0 else (1, -8, 10)
        return [(iv.cos(k * a), iv.sin(k * a)) for k in m]

    @lru_cache(None)
    def body(bs):
        center = (60 if bs == 0 else 240) * deg
        hold = (36 if bs == 0 else 144) * deg - number(".21")
        hnew = (20 if bs == 0 else 160) * deg - number(".21")
        hb = (45 if bs == 0 else 135) * deg - number(".21")
        hc = (35 if bs == 0 else 145) * deg - number(".052")
        return center, iv.cos(center), iv.sin(center), hold, hnew, hb, hc

    def angle_map(y, h, hold, hn):
        return (1 - h) * hold * y + h * hn * tanh(2 * y) / th2

    def inv(v, h, hold, hn):
        lo, hi = -1.0, 1.0
        for _ in range(25):
            y = (lo + hi) / 2
            if (1 - h) * hold * y + h * hn * math.tanh(2 * y) / math.tanh(2) < v:
                lo = y
            else:
                hi = y
        return (lo + hi) / 2

    def cell(i, j, c):
        side = (c - 1) // 4
        which = (c - 1) % 4
        bs = which % 2
        cen, cs, sn, hold, hn, hb, hc = body(bs)
        A, eps = radius_factors(i, side)
        B = angle_factors(j, side)
        X = A[0] * B[0][0] + number(".025") * (A[1] * B[1][0] + A[2] * B[2][0])
        Y = A[0] * B[0][1] + number(".025") * (A[1] * B[1][1] + A[2] * B[2][1])
        R = iv.sqrt(X**2 + Y**2)
        if not R > eps:
            return False
        lo = lower(R - eps)
        hi = upper(R + eps)
        er = iv.atan2(eps, iv.sqrt(R**2 - eps**2))
        delta = iv.atan2(Y * cs - X * sn, X * cs + Y * sn)
        angle = delta + interval(-er, er)
        if which < 2:
            if not lo >= number("2.12") or not hi < number(21):
                return False

            # Both angular transition profiles are monotone; separate the two
            # disjoint transition intervals by including the middle plateau.
            def al(r):
                a = 1 - capcut(r, number("3.4"), number("3.6"))
                b = 1 - capcut(r, number("10.84"), number("6.96"))
                return -10 * deg * b, hold + (hb - hold) * a + (hc - hb) * b

            ar, hr = al(lo)
            as_, hs = al(hi)
            ang = angle - interval(as_, ar)
            widths = [hr.a, hs.a]
            if lo <= number("10.84") and hi >= number(7):
                widths.append(hb.a)
            half = min(widths)
            return ((interval(lo, hi) - number("11.4")) / number("9.6")) ** 24 + (
                ang / half
            ) ** 24 < 1
        if not lo > number(".95") or not hi < number("3.4"):
            return False
        hlo = lower(capcut(hi, number("1.11"), number(".55")))
        hhi = upper(capcut(lo, number("1.11"), number(".55")))
        ylo = (
            min(
                inv(float(angle.a), float(h), float(hold.a), float(hn.a))
                for h in (hlo, hhi)
            )
            - 3e-6
        )
        yhi = (
            max(
                inv(float(angle.b), float(h), float(hold.a), float(hn.a))
                for h in (hlo, hhi)
            )
            + 3e-6
        )
        if ylo <= -1 or yhi >= 1:
            return False
        yl = point(ylo)
        yr = point(yhi)
        # These two endpoint inequalities certify all inverse angles, independent
        # of accuracy of the floating bisections that proposed the endpoints.
        if not all(
            angle_map(yl, h, hold, hn) < angle.a
            and angle_map(yr, h, hold, hn) > angle.b
            for h in (hlo, hhi)
        ):
            return False
        tt = cen + hn * interval(tanh(2 * yl), tanh(2 * yr)) / th2
        r0 = upper(
            number("11.4")
            - number("9.6") * (1 - max(abs(yl).b, abs(yr).b) ** 24) ** (number(1) / 24)
        )
        S = cf[0] + sum(
            cf[m] * iv.cos(m * tt) + cf[order + m] * iv.sin(m * tt)
            for m in range(1, order + 1)
        )
        ub = number(".065")
        if S < 0:
            E = iv.exp(2 * S.b / number(".4515"))
            ub = upper(
                number(".065")
                * number(".738")
                * (E - 1)
                / (number(".065") + number(".838") * E)
            )
        co = upper(iv.cos(9 * tt))
        W = lower(iv.exp(-point(record["nose"]) * (1 + co)))
        target = (
            1 + number(".05") * co + point(record.get("tips", ".004")) - number("1.8")
        )
        f = max(upper((1 - W) * ub + W * target), upper(target))
        bound = r0 + (capcut(r0, number("1.93"), number(".19")) * f if f < 0 else f)
        return lo > bound

    assert record["near"] and record["wide"] and record["retwist"]
    assert record["nose"] > 0 and record.get("tips", 0.004) == 0.004
    fail = []
    for i, j in front:
        c = int(codes[i, j])
        if not cell(int(i), int(j), c):
            fail.append((int(i), int(j), c))
    if fail:
        raise AssertionError(f"{len(fail)} frontier cells did not pass: {fail[:10]}")
    # Account for all cells touching roots, including roots on mesh edges.
    root = iv.log(20 + iv.sqrt(399)) * n / (9 * iv.log(number("1.8")))
    ix = range(math.floor(float(root.a)) - 1, math.floor(float(root.b)) + 2)
    mask, _ = test(codes)
    assert mask[0].all() and not mask[-1].any()
    assert all(
        not mask[i, (p + j) % nt]
        for i in ix
        for p in [int(nt * v // 360) for v in range(20, 360, 40)]
        for j in (-1, 0, 1)
    )
    print("Interval-verified frontier cells:", len(front), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, default=600)
    ap.add_argument("--cache")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--read-cache")
    args = ap.parse_args()
    rec = json.loads(RECORD.read_text())
    codes = np.load(args.read_cache)["codes"] if args.read_cache else grid(args.n, rec)
    mask, front = test(codes)
    if args.verify:
        replay(codes, front, rec)
    if args.cache:
        np.savez_compressed(args.cache, codes=codes, front=front)


if __name__ == "__main__":
    main()
