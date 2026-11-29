"""Rational simultaneous characteristic escape for the band-20 central walls."""

import json
import math
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

from counterexample_peripheral_dipole_certificate import J, j1_sign

HERE = Path(__file__).parent
K = F("12.092744389588")
ROOT_ERROR = F("1e-18")
LOW_MODE_BUDGET = F("0.0001")  # Real radial coefficients of degrees 0 through 2, in kr.
PASS_RADIUS = F(".231")
GRID = 10**42
WEIGHTED_BUDGET = F(".001")


def times(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def angle_centers(count=13):
    # Machin's identity and the alternating-series remainder.
    def arctan(x):
        return sum((-1) ** i * x ** (2 * i + 1) / (2 * i + 1) for i in range(16))

    pi = F("3.141592653589793")
    nominal = 16 * arctan(F(1, 5)) - 4 * arctan(F(1, 239))
    assert abs(pi - nominal) + 20 * F(1, 5) ** 33 / 33 < F("1e-15")
    # 0.96*sin(pi/13) is the largest allowed native radial size.
    x = (pi + F("1e-15")) / 13
    assert F(".96") * (x - x**3 / 6 + x**5 / 120) < F(".229744")
    output = []
    for j in range(-(count // 2), count // 2 + 1):
        angle = 2 * pi * j / count
        value = [F(1), F(0)]
        term = (F(1), F(0))
        for m in range(1, 31):
            term = times(term, (0, angle / m))
            value[0] += term[0]
            value[1] += term[1]
        # Real Taylor remainder for exp(i angle), plus pi input error.
        assert abs(angle) ** 31 / math.factorial(31) + F("1e-15") < F("1e-10")
        output.append(tuple(F(int(a * 10**10), 10**10) for a in value))
    return output  # Euclidean error smaller than 1e-9 for each.


def radial_coefficients(name, scale=K):
    record = json.loads((HERE / name).read_text(), parse_float=Decimal)[0]
    wall = [F(x) for x in record["wall"]]
    degree = (len(wall) - 1) // 2
    assert len(wall) == 2 * degree + 1 and record["limit"] == Decimal(".2")
    out = {0: ((J + wall[0]) / scale, F(0))}
    for m in range(1, degree + 1):
        a, b = wall[m] / (2 * scale), wall[degree + m] / (2 * scale)
        out[m] = (a, -b)
        out[-m] = (a, b)
    return out


def ray_coefficients(radial, shift, point):
    # The exact unit-circle seed comes from the rational tangent half-angle.
    unit = ((1 - point**2) / (1 + point**2), 2 * point / (1 + point**2))
    powers = {0: (F(1), F(0))}
    for m in range(1, max(radial) + 2):
        powers[m] = times(powers[m - 1], unit)
        powers[-m] = (powers[m][0], -powers[m][1])
    out = []
    for m, coefficient in radial.items():
        n = m + shift
        a, b = times(coefficient, powers[n])
        out.append((n, F(int(a * GRID), GRID), F(int(b * GRID), GRID)))
    return out


def verify_track(
    coefficients,
    centers,
    outer,
    *,
    scale=K,
    budget=LOW_MODE_BUDGET,
    clearance=PASS_RADIUS,
):
    todo = [(F(1), outer, 0)]
    accepted = depth = 0
    while todo:
        lo, hi, level = todo.pop()
        mid = (lo + hi) / 2
        re = im = value_roundoff = slope = F(0)
        for n, a, b in coefficients:
            power = mid**n
            re += a * power
            im += b * power
            value_roundoff += 2 * power / GRID
            peak = (hi if n - 1 >= 0 else lo) ** (n - 1)
            slope += abs(n) * (abs(a) + abs(b) + F(2, GRID)) * peak
        perturb = (budget * hi**3 + ROOT_ERROR * hi) / scale
        radius = (
            clearance + F("1e-9") + perturb + value_roundoff + slope * (hi - lo) / 2
        )
        if all((re - a) ** 2 + (im - b) ** 2 > radius**2 for a, b in centers):
            accepted += 1
            depth = max(depth, level)
        else:
            assert level < 40, (float(mid), level)
            todo.extend(((lo, mid, level + 1), (mid, hi, level + 1)))
    return accepted, depth


def verify(name, seed, outer):
    radial = radial_coefficients(name)
    degree = max(radial)
    assert degree >= 3
    # On every angle |t|>=OUTER lower-bound |R(t)|/|t| by
    # |t|^(degree-1) times this constant. Include all permitted low modes.
    lead = max(map(abs, radial[degree]))
    lower = lead - sum(
        (abs(a) + abs(b)) * outer ** (m - degree)
        for m, (a, b) in radial.items()
        if m < degree
    )
    lower -= (
        LOW_MODE_BUDGET * outer ** (2 - degree) + ROOT_ERROR * outer ** (-degree)
    ) / K
    outer_min = lower * outer ** (degree - 1)
    assert outer_min - WEIGHTED_BUDGET / (K * outer) > 2
    assert PASS_RADIUS - outer * WEIGHTED_BUDGET / K > F(".2304")
    # Over the compact segment the previous implication leaves positive room
    # for arbitrarily high finite harmonic corrections in the weighted norm.
    centers = angle_centers()
    for shift in (1, -1):
        intervals, depth = verify_track(
            ray_coefficients(radial, shift, seed), centers, outer
        )
        print(
            name,
            f"shift {shift:+d}",
            "real intervals",
            intervals,
            "maximum bisection depth",
            depth,
        )
    print(
        "both track distances to every center exceed",
        float(PASS_RADIUS),
        "all-angle modulus lower bound on |t|=",
        float(outer),
        outer_min.numerator // outer_min.denominator,
    )


if __name__ == "__main__":
    assert j1_sign(J - ROOT_ERROR)[0] > 0 and j1_sign(J + ROOT_ERROR)[1] < 0
    verify(
        "counterexample_peripheral_band20_304_fit40.json", F(-14141, 10000), F(14, 5)
    )
    verify("counterexample_peripheral_band20_304.json", F(-6889, 10000), F(7))
