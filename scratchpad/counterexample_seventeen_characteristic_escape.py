"""Rational disjoint-preimage and g-track test for two moving 17-owner geometries."""

import json
from decimal import Decimal
from fractions import Fraction as F

from counterexample_laurent_escape_certificate import (
    HERE,
    ROOT_ERROR,
    LOW_MODE_BUDGET,
    angle_centers,
    radial_coefficients,
    ray_coefficients,
    times,
    verify_track,
    j1_sign,
    J,
)

DEGREE = 10
GRID = 10**12
N = 1024
OWNER_RADIUS = F(".18415")
AUXILIARY_RADIUS = F(".1843")
OUTER = F("3.5")
INNER = F("1.3")
WEIGHTED_BUDGET = F(".0005")


def angular_sample_rows():
    for j in range(-N, N + 1):
        z = (N * N - j * j, 2 * N * j)
        den = N * N + j * j
        power = (1, 0)
        divisor = 1
        row = [GRID]
        opposite = [GRID]
        for m in range(1, DEGREE + 1):
            power = times(power, z)
            divisor *= den
            co, si = (part * GRID // divisor for part in power)
            row.extend((co, si))
            sign = (-1) ** m
            opposite.extend((sign * co, sign * si))
        yield row
        yield opposite


def exp_upper(x):
    assert 0 < x < 4
    total = term = F(1)
    for j in range(1, 25):
        term *= x / j
        total += term
    return total + term * x / 25 / (1 - x / 26)


def native_disks(record):
    assert len(record["outer"]) == 17 and record["degree"] == DEGREE
    assert record["limit"] == Decimal(".2") and record["fill"] == Decimal(".8")
    exact = [[F(v) for v in row] for row in record["outer"]]
    for row in exact:
        assert len(row) == 2 * DEGREE + 1 and sum(map(abs, row)) < 1
        assert (
            sum(
                m * (abs(row[2 * m - 1]) + abs(row[2 * m]))
                for m in range(1, DEGREE + 1)
            )
            < 3
        )
    rounded = [[int(v * GRID) for v in row] for row in exact]
    bound = [-(GRID**2)] * len(exact)
    for basis in angular_sample_rows():
        for i, coef in enumerate(rounded):
            bound[i] = max(bound[i], sum(a * b for a, b in zip(coef, basis)))
    # Every angle is within 1/N of the grid, since |(2 atan q)'|<=2.
    # Basis and coefficient rounding in the dot product cost below 23/GRID.
    series = max(F(v, GRID**2) for v in bound) + F(3, N) + F(23, GRID)
    assert series < F(".325")
    expo = exp_upper(2 * series / F(".2"))
    tanh = (expo - 1) / (expo + 1)
    motion = [[F(v) for v in row] for row in record["motions"]]
    assert len(motion) == 17 and all(len(row) == 4 for row in motion)
    x = F("3.141592653589795") / 17
    max_radius = (
        F(".8")
        * (x - x**3 / 6 + x**5 / 120)
        * exp_upper(max(m[3] for m in motion))
        * (1 + F(".2") * tanh)
    )
    assert max_radius < OWNER_RADIUS
    roots = angle_centers(count=17)
    centers = []
    for i, (dx, dy, _, _) in enumerate(motion):
        a, b = roots[(i + 8) % 17]
        centers.append((a + dx, b + dy))
    for i, (a, b) in enumerate(centers):
        # Include the root-of-unity coordinate approximation from angle_centers.
        assert (F(".82") + AUXILIARY_RADIUS + F("1e-9")) ** 2 < a * a + b * b
        assert a * a + b * b < (F("1.2") - AUXILIARY_RADIUS - F("1e-9")) ** 2
        for c, d in centers[:i]:
            assert (a - c) ** 2 + (b - d) ** 2 > (2 * AUXILIARY_RADIUS + F("2e-9")) ** 2
    return centers, series, max_radius


def verify(name, seed):
    record = json.loads((HERE / name).read_text(), parse_float=Decimal)[0]
    centers, series, native_radius = native_disks(record)
    scale = F(record["wavenumber"])
    radial = radial_coefficients(name, scale)
    degree = max(radial)
    assert degree == 45 and INNER**2 > F("1.2") / F(".82")
    # The upper bound on 1<=|t|<=INNER uses the larger allowed weight at OUTER
    # for the additional arbitrary-degree perturbation.
    inner_radial = sum(
        (abs(a) + abs(b)) * INNER ** max(0, m) for m, (a, b) in radial.items()
    )
    inner_radial += (LOW_MODE_BUDGET * INNER**2 + WEIGHTED_BUDGET + ROOT_ERROR) / scale
    assert INNER * inner_radial < F(".82")
    lead = max(map(abs, radial[degree]))
    lower = lead - sum(
        (abs(a) + abs(b)) * OUTER ** (m - degree)
        for m, (a, b) in radial.items()
        if m < degree
    )
    lower -= (
        LOW_MODE_BUDGET * OUTER ** (2 - degree)
        + (WEIGHTED_BUDGET + ROOT_ERROR) * OUTER ** (-degree)
    ) / scale
    assert lower * OUTER ** (degree - 1) > 2
    # g is tested against conjugated centers because the physical projection is conjugate(g).
    conjugated = [(a, -b) for a, b in centers]
    clearance = F(".1845")
    assert clearance - OUTER * WEIGHTED_BUDGET / scale > AUXILIARY_RADIUS
    intervals, depth = verify_track(
        ray_coefficients(radial, -1, seed),
        conjugated,
        OUTER,
        scale=scale,
        clearance=clearance,
    )
    print(
        name,
        "native radius upper",
        float(native_radius),
        "series upper",
        float(series),
        "both projections in inner annulus below",
        float(INNER * inner_radial),
        "g-only intervals",
        intervals,
        "depth",
        depth,
        "clearance above",
        float(clearance),
        "full-circle lower projected modulus",
        float(lower * OUTER ** (degree - 1)),
    )


if __name__ == "__main__":
    assert j1_sign(J - ROOT_ERROR)[0] > 0 and j1_sign(J + ROOT_ERROR)[1] < 0
    verify("counterexample_moving_seventeen_physical26.json", F(-24764, 100000))
    verify("counterexample_moving_seventeen_band24_fit45.json", F(-7312, 100000))
