"""Verify a closed polar frontier against the two inward native faces.

Each polar piece below is subdivided into straight chords in the t-plane.
Projected chord boxes are checked against the *filled* physical sectors.
"""

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path
from counterexample_exponential_end_access import (
    BOX,
    C,
    anchor,
    expi,
    iv,
    num,
    q_coeffs,
)

BASE = Path(__file__).with_name("counterexample_asymmetric_native_choice.json")
REC = Path(__file__).with_name("counterexample_two_inward_faces.json")
DEG = iv.pi / 180
PIVOTS = [
    ("2.428", "0.07956"),
    ("2.512", "31.39956"),
    ("3.028", "37.51956"),
    ("2.572", "145.51956"),
    ("2.572", "253.51956"),
    ("2.854", "307.51956"),
    ("2.482", "328.03956"),
    ("2.428", "360.07956"),
]


def hull(a, b):
    return num([a.a, b.b])


def midpoint(a):
    return float(a.mid)


def down0(x):
    if x <= 0:
        return num(1)
    if x >= 1:
        return num(0)
    return (1 - x) ** 4 * (1 + 4 * x + 10 * x * x + 20 * x**3)


def up(r, a, b):
    x = (r - num(a)) / (num(b) - num(a))
    return hull(1 - down0(x.a), 1 - down0(x.b))


def wrap(x):
    return x - 2 * iv.pi * round(midpoint(x) / (2 * math.pi))


def oldcut0(r, inner, cap):
    y = (r - inner) / (cap - inner)
    if y <= 0:
        return num(1)
    if y >= 1:
        return num(0)
    if y <= num(".8"):
        return 1 - y / num(".9")
    s = (y - num(".8")) / num(".2")
    return (
        num(".2")
        * (num(".5") - s + 7 * s**5 - 14 * s**6 + 10 * s**7 - num("2.5") * s**8)
        / num(".9")
    )


def oldcut(r, inner, cap):
    return hull(oldcut0(r.b, inner, cap), oldcut0(r.a, inner, cap))


def fd(x):
    p = max(0.0, min(1.0, x))
    return (1 - p) ** 4 * (1 + 4 * p + 10 * p * p + 20 * p**3)


def fcut(r, inner):
    y = max(0.0, min(1.0, (r - inner) / (1.858 - inner)))
    if y <= 0.8:
        return 1 - y / 0.9
    s = (y - 0.8) / 0.2
    return 0.2 * (0.5 - s + 7 * s**5 - 14 * s**6 + 10 * s**7 - 2.5 * s**8) / 0.9


def root(g, low, high):
    for _ in range(32):
        t = (low + high) / 2
        if g(t) < 0:
            low = t
        else:
            high = t
    return (low + high) / 2


def inverse_inward(r, h):
    if r.a > num("1.975") or h.b <= 0:
        return r
    if r.b + h.b < num("1.94"):
        return r + h

    def bound(rv, hv, sgn):
        def f(a):
            return a - hv * fd((a - 1.94) / 0.035) - rv

        return num(str(root(f, rv - 1e-5, rv + hv + 1e-5) + sgn * 2e-8))

    a = bound(float(r.a), float(h.a), -1)
    b = bound(float(r.b), float(h.b), 1)
    if not (
        a - h.a * (1 - up(a, "1.94", "1.975")) < r.a
        and b - h.b * (1 - up(b, "1.94", "1.975")) > r.b
    ):
        raise ValueError("inward inverse enclosure failed")
    return hull(a, b)


def inverse_base(r, d, inner, cap):
    if r.a >= cap:
        return r
    if r.a <= inner + d.b:
        return None

    def bound(rv, dv, sgn):
        def f(a):
            return a + dv * fcut(a, float(inner.mid)) - rv

        return num(
            str(
                root(f, float(inner.a) - 1e-5, max(1.858, rv + 0.37) + 1e-5)
                + sgn * 2e-8
            )
        )

    a = bound(float(r.a), float(d.b), -1)
    b = bound(float(r.b), float(d.a), 1)
    if not (
        a + oldcut(a, inner, cap) * d.b < r.a and b + oldcut(b, inner, cap) * d.a > r.b
    ):
        raise ValueError("base inverse enclosure failed")
    return hull(a, b)


def filled(z, params, owner=None):
    inner, p, x = params
    cap = num("1.858")
    r = abs(z)
    if r.b < num("1.22") or r.a > 21:
        return False
    guide = num(str(math.atan2(midpoint(z.imag), midpoint(z.real))))
    rot = z * expi(-guide)
    t = guide + iv.atan2(rot.imag, rot.real)
    h = num(0)
    for d, w, cen in ((p[0], p[2], "33.4"), (p[1], p[3], "-63.6")):
        gap = abs(wrap(t - num(cen) * DEG))
        v = (gap - num(".016")) / (w - num(".016"))
        h += d * hull(down0(v.b), down0(v.a))
    rb = inverse_inward(r, h)
    if rb.a < cap:
        S = x[0] + sum(
            x[m] * iv.cos(m * t) + x[6 + m] * iv.sin(m * t) for m in range(1, 7)
        )
        lo = num("-.36")
        hi = num(".071")

        def shift(s):
            e = iv.exp(4 * s / (hi - lo))
            return hi * (-lo) * (e - 1) / (hi - lo * e)

        rb = inverse_base(rb, hull(shift(S.a), shift(S.b)), inner, cap)
        if rb is None:
            return False
    if rb.a <= inner or rb.b >= 21:
        return False
    cut = oldcut(rb, inner, cap)
    be = up(rb, "2.085", "3.61")
    by = up(rb, "4.04", "7")
    far = up(rb, "10.84", "17.8")
    u = (rb - num("2.085")) / num("1.525")

    def bump0(s):
        if s <= 0 or s >= 1:
            return num(0)
        return (4 * s * (1 - s)) ** 4

    pa, pb = bump0(u.a), bump0(u.b)
    bump = hull(
        min(pa.a, pb.a), num(1) if u.a <= 0.5 and u.b >= 0.5 else max(pa.b, pb.b)
    )
    level = ((rb - (21 + inner) / 2) / ((21 - inner) / 2)) ** 80
    for ix, (cd, hd, outerh) in enumerate(((40, 40, "40.5"), (220, 140, "139.5"))):
        if owner is not None and owner != ix:
            continue
        cen = (num(cd) + num(140) / 9 * be) * DEG
        cen += (num(cd + 5) * DEG - cen) * far
        H = num(hd) * DEG - num(".44") + num(".33") * be - num(".14") * by
        H += (num(outerh) * DEG - num(".052") - H) * far
        H += bump * x[14] + cut * x[15]
        cen += bump * x[13]
        if H.a > 0 and level + (wrap(t - cen) / H) ** 80 < 1:
            return True
    return False


def params(path):
    p = list(
        map(num, json.loads(Path(path).read_text(), parse_float=str)["parameters"])
    )
    base = json.loads(BASE.read_text(), parse_float=str)
    x = list(map(num, base["x"]))
    for i, delta in zip((0, 1, 7, 13, 14), p[4:]):
        x[i] += delta
    assert abs(p[0]) + abs(p[1]) < num(".36")
    assert p[0] >= 0 and p[1] >= 0 and min(p[2].a, p[3].a) > num(".016")
    assert abs(x[15]) < num(".2") and abs(x[14]) < num(".1")
    inner = num(base["inner"])
    assert num(".071") < num(".9") * (num("1.858") - inner)
    return inner, p, x


def advance(t, s, z, w, q, check=None):
    dt = s - t
    u = t + num([0, 1]) * dt
    mid = (t + s) / 2
    Q = sum(v * u**m for m, v in q.items())
    rh = iv.exp(Q)
    if check:
        v = num([0, 1]) * dt * rh
        zz = z + v
        ww = w - v / u**2
        if not check(zz, ww):
            raise ArithmeticError("physical inclusion failed")
    first = sum(abs(m * v * u ** (m - 1)).b for m, v in q.items())
    second = sum(abs(m * (m - 1) * v * u ** (m - 2)).b for m, v in q.items())
    pref = abs(dt).b ** 3 * iv.exp(Q.real.b) / 24
    ez = pref * (first**2 + second)
    rm = abs(u).a
    ew = pref * (first**2 + second + 4 * first / rm + 6 / rm**2) / rm**2
    Qm = sum(v * mid**m for m, v in q.items())
    change = dt * iv.exp(Qm)
    return z + change + C(BOX * ez, BOX * ez), w - change / mid**2 + C(
        BOX * ew, BOX * ew
    )


def start(r, theta, q, steps):
    z = anchor(theta, q)
    w = C(z.real, -z.imag)
    t = e = expi(theta)
    m = max(1, int(math.ceil((float(r.b) - 1) * steps)))
    for i in range(1, m + 1):
        s = e * (1 + (r - 1) * i / m)
        z, w = advance(t, s, z, w, q)
        t = s
    return t, z, w


def run(path, pivots=PIVOTS, precision=0.0011, radial_steps=150):
    assert Fraction(pivots[-1][0]) == Fraction(pivots[0][0])
    assert Fraction(pivots[-1][1]) - Fraction(pivots[0][1]) == 360
    assert all(Fraction(radius) > Fraction("2.42") for radius, _ in pivots)
    par = params(path)
    q = q_coeffs()
    scale = num([".995", ".997"])
    turn = scale * expi(num([".7319", ".7322"]))
    strip = num("17.68")
    right = num("18.1") * expi(10 * DEG)
    left = C("-18.1")
    assert right.real > strip and left.real < -strip
    assert filled(right, par, 0) and filled(left, par, 1)
    extrema = [0.0, 0.0]
    boxes = [[num(1000), num(-1000)] for _ in range(4)]

    def check(z, w):
        z = z * turn
        g = C(w.real, -w.imag) * turn
        for bounds, value in zip(boxes, (z.real, z.imag, g.real, g.imag)):
            bounds[0] = min(bounds[0], value.a)
            bounds[1] = max(bounds[1], value.b)
        width = max(abs(z.real).b, abs(g.real).b)
        assert width < strip
        extrema[0] = max(extrema[0], float(width))
        for candidate in sorted((z, g), key=lambda v: float(abs(v).b)):
            radius = abs(candidate).b
            if radius < num("18.2") and filled(candidate, par):
                extrema[1] = max(extrema[1], float(radius))
                return True
        return False

    count = 0
    for idx, ((a, b), (c, d)) in enumerate(zip(pivots, pivots[1:])):
        ra, rb = num(a), num(c)
        ta, tb = num(b) * DEG, num(d) * DEG
        parts = math.ceil(
            max(abs(float((rb - ra).mid)), abs(float((tb - ta).mid))) / precision
        )
        assert tb.a > ta.b and (tb - ta) / parts < DEG
        assert min(ra.a, rb.a) * iv.cos(DEG / 2) > num("2.42")
        for i in range(parts):
            r = ra + (rb - ra) * i / parts
            theta = ta + (tb - ta) * i / parts
            if i % 50 == 0:
                t, z, w = start(r, theta, q, radial_steps)
            s = (ra + (rb - ra) * (i + 1) / parts) * expi(
                ta + (tb - ta) * (i + 1) / parts
            )
            try:
                z, w = advance(t, s, z, w, q, check)
            except ArithmeticError:
                print(
                    "failed",
                    idx,
                    i,
                    "r",
                    float(r.a),
                    "deg",
                    float((theta / DEG).a),
                    "zbox",
                    z * turn,
                    "gbox",
                    C(w.real, -w.imag) * turn,
                    flush=True,
                )
                raise
            t = s
            count += 1
        print("verified polar piece", idx, "with chords", parts, flush=True)
    print("largest radius of a required material witness", extrema[1], flush=True)
    for label, (low, high) in zip(("Re Z", "Im Z", "Re G", "Im G"), boxes):
        print(
            label,
            "outward bounds to .001",
            math.floor(float(low) * 1000 - 1e-9) / 1000,
            math.ceil(float(high) * 1000 + 1e-9) / 1000,
            flush=True,
        )
    print(
        "max certified absolute real projection on polygon",
        extrema[0],
        "strict strip width",
        float(strip.b),
        flush=True,
    )
    print(
        "verified closed barrier, chords",
        count,
        "max parameter radius",
        max(float(x[0]) for x in pivots),
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", type=Path, default=REC)
    ap.add_argument("--precision", type=float, default=0.0011)
    ap.add_argument("--radial-steps", type=int, default=150)
    args = ap.parse_args()
    run(args.record, precision=args.precision, radial_steps=args.radial_steps)
