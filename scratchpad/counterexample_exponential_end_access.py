"""Interval tests of finite exponential-curvature ends against both ordinary hosts.

The coefficient box is conditional on exact closure (rho_1=rho_-1=0).
No assumption about exact spectral multiplicity enters the access test.
"""

import json
from functools import lru_cache
from math import factorial
from pathlib import Path
from mpmath import iv

iv.dps = max(iv.dps, 25)
num = iv.mpf
C = iv.mpc
base = Path(__file__).parent
SCALE = num([".995", ".997"])
BOX = num([-1, 1])
deg = iv.pi / 180


def expi(t):
    return C(iv.cos(t), iv.sin(t))


def q_coeffs():
    a = num([".000025", ".000035"])
    b = a
    c = num(["-.00298", "-.00295"])
    d = num([".00295", ".00298"])
    positive = {
        1: C(c, -d) / 2,
        2: -num("1.5") * C(a, -b),
        3: C("-.04"),
        4: -num(".0525") * expi(iv.pi / 4),
    }
    q = {**positive, **{-m: C(co.real, -co.imag) for m, co in positive.items()}}
    assert sum(abs(co).b for co in q.values()) < num(".192")
    return q


def anchor(phi, q):
    # exp(q) in the Laurent Wiener algebra. Each primitive multiplier
    # 1/(m+1), omitting ±1, has norm at most one.
    acc = {0: C(1)}
    power = {0: C(1)}
    for n in range(1, 5):
        term = {}
        for j, v in power.items():
            for m, c in q.items():
                term[j + m] = term.get(j + m, 0) + c * v
        power = term
        for n0, v in term.items():
            acc[n0] = acc.get(n0, 0) + v / factorial(n)
    rem = iv.exp(num(".192")) * num(".192") ** 5 / factorial(5)
    return sum(
        v * expi((m + 1) * phi) / (m + 1) for m, v in acc.items() if abs(m) != 1
    ) + C(BOX * rem, BOX * rem)


def path(j, q, steps=640):
    phi = -iv.pi / 16 + j * iv.pi / 2
    e = expi(phi)
    z = anchor(phi, q)
    w = C(z.real, -z.imag)
    yield z, w, False
    # The leading coefficient is exactly negative real on each central ray.
    A = {m: co * expi(m * phi) for m, co in q.items()}
    A[4] = C("-.0525")
    A[-4] = A[4]
    h = num(4) / steps
    for i in range(steps):
        r = 1 + h * num([i, i + 1])
        Q = sum(v * (r**m) for m, v in A.items())
        rho = iv.exp(Q)
        dz = e * rho
        dw = -C(e.real, -e.imag) * rho / r**2
        # This box contains every intermediate complex point of the segment.
        yield z + h * num([0, 1]) * dz, w + h * num([0, 1]) * dw, False
        # Midpoint integration for the accumulated endpoint. Error bounds
        # hold separately for the two real components of each primitive.
        mid = 1 + h * num(2 * i + 1) / 2
        rhom = iv.exp(sum(v * mid**m for m, v in A.items()))
        first = sum(abs(m * v * (r ** (m - 1))).b for m, v in A.items())
        second = sum(abs(m * (m - 1) * v * (r ** (m - 2))).b for m, v in A.items())
        pref = h**3 * iv.exp(Q.real.b) / 24
        ez = pref * (first**2 + second)
        ew = pref * (first**2 + second + 4 * first / r.a + 6 / r.a**2) / r.a**2
        z += h * e * rhom + C(BOX * ez, BOX * ez)
        w -= h * C(e.real, -e.imag) * rhom / mid**2 + C(BOX * ew, BOX * ew)
    # At r≥5, Re(q)≤-.04 r^4. The tangent bound for the convex
    # function .04 r^4 proves the displayed integral estimate.
    loss = sum(abs(v).b * num(5) ** (m - 4) for m, v in A.items() if m != 4)
    assert loss < num(".0125")
    rem = iv.exp(num(-25)) / 20
    yield z + C(BOX * rem, BOX * rem), w + C(BOX * rem / 25, BOX * rem / 25), True


@lru_cache(maxsize=12)
def raw_endpoint_box(j, steps=640):
    """Enclose both unscaled complex primitives at the j-th outward end."""
    if j not in range(4):
        raise ValueError("The four fourth-order decay sectors are indexed 0 through 3.")
    for z, w, end in path(j, q_coeffs(), steps):
        if end:
            return z, w
    raise AssertionError("Missing asymptotic tail.")


def endpoint_box(j, orientation="0", scale="0.99617", steps=640):
    """Return physical interval boxes (Z, conjugate W) for a specified rotation and dilation."""
    z, w = raw_endpoint_box(j, steps)
    turn = num(scale) * expi(num(orientation))
    return turn * z, turn * C(w.real, -w.imag)


def native_record(name):
    rec = json.loads((base / name).read_text(), parse_float=str)
    return rec["degree"], [num(v) for v in rec["x"]], num(rec["inner"])


def outside(z, host):
    d, x, inner = host
    r = abs(z)
    ang = iv.atan2(z.imag, z.real)
    # All controls have displacement at least -.36 and no material is moved
    # inwards from r_old ≥1.858.
    if r < inner - num(".36"):
        return True
    # Below r=2.085 the two original aperture half-widths are .44.
    # The angular normal-coordinate y is at most one on each filled sector.
    if (
        r < num("2.085")
        and min(abs(ang).b, abs(ang - 80 * deg).b) < num(".44") - abs(x[-2]).b
    ):
        return True
    S = x[0] + sum(
        x[m] * iv.cos(m * ang) + x[d + m] * iv.sin(m * ang) for m in range(1, d + 1)
    )
    up = num(".071")
    low = num("-.36")
    E = iv.exp(4 * S.a / (up - low))
    shift = up * (-low) * (E - 1) / (up - low * E)
    # For fixed physical angle r_old+cut(r_old)*shift is increasing.
    # The cutoff has |cut'|≤1/(.9(1.858-inner)) and shift≤.071.
    assert up < num(".9") * (num("1.858") - inner)
    return r < inner + shift


def in_material(z, host):
    _, _, inner = host
    r = abs(z)
    if not (r > num("1.858") and r < num("2.085")):
        return False
    # Here all controls vanish, and the ordinary old/physical coordinates
    # agree. The square-free angular interval is tested on simple lifts.
    t = iv.atan2(z.imag, z.real)
    radial = ((r - (21 + inner) / 2) / ((21 - inner) / 2)) ** 80
    for c, h in ((40, 40), (220, 140)):
        for sign in (-1, 0, 1):
            y = (t - c * deg + sign * 2 * iv.pi) / (h * deg - num(".44"))
            if radial + y**80 < 1:
                return True
    return False


def main():
    q = q_coeffs()
    hosts = [
        (
            "turned",
            native_record("counterexample_asymmetric_native_choice.json"),
            expi(num([".7319", ".7322"])),
        ),
        (
            "unturned",
            native_record("counterexample_product_gap_control_unfiltered.json"),
            C(1),
        ),
    ]
    expected = {
        "turned": (True, False, False, True),
        "unturned": (True, True, False, True),
    }
    for j in range(4):
        flags = {name: True for name, _, _ in hosts}
        for z, w, end in path(j, q):
            for name, host, turn in hosts:
                Z = SCALE * turn * z
                G = SCALE * turn * C(w.real, -w.imag)
                if flags[name]:
                    flags[name] = outside(Z, host) and outside(G, host)
                if end:
                    if expected[name][j]:
                        assert flags[name], (name, j)
                        status = "accessible entire ray and tail"
                    else:
                        assert in_material(Z, host), (name, j)
                        status = "z endpoint trapped in native material"
                    assert abs(Z) > num("1.59")
                    print(
                        name,
                        j,
                        status,
                        "|z|",
                        float(abs(Z).a),
                        float(abs(Z).b),
                        "|w|",
                        float(abs(G).a),
                        float(abs(G).b),
                        flush=True,
                    )


if __name__ == "__main__":
    main()
