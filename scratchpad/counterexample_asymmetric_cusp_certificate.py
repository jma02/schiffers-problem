"""Interval check for an accessible cusp of the real-analytic asymmetric insert."""

import json
from math import comb
from pathlib import Path

from mpmath import iv

iv.dps = 32
interval = iv.mpf
C = iv.mpc


def wall():
    harmonics = range(-4, 5)
    a = interval([".000012", ".000016"])
    b = interval([".000012", ".000016"])
    last = interval(".0035") * C(iv.cos(iv.pi / 4), iv.sin(iv.pi / 4))
    h = [
        C(last.real, -last.imag),
        interval(".005"),
        C(a, b) / 2,
        0,
        1,
        0,
        C(a, -b) / 2,
        interval(".005"),
        last,
    ]
    coefficient = [(1 - m * m) * v for m, v in zip(harmonics, h)]
    center = C("1.91575", "-.29570")
    radius = interval(".0015")
    taylor = [
        sum(comb(m, j) * coefficient[m] * center ** (m - j) for m in range(j, 9))
        for j in range(9)
    ]
    assert (
        abs(taylor[0]) + sum(abs(taylor[j]) * radius**j for j in range(2, 9))
        < abs(taylor[1]) * radius
    )
    root = C(
        center.real + interval([-1, 1]) * radius,
        center.imag + interval([-1, 1]) * radius,
    )
    start = root / abs(root)
    largest = interval(0)
    for j in range(512):
        p = interval([j, j + 1]) / 512
        # Both endpoints are intervals containing the initial unit parameter and
        # its root. This form avoids cancellation loss over short subintervals.
        t = start + p * (root - start)
        z = sum((1 - m) * v * t ** (m + 1) for m, v in zip(harmonics, h))
        w = sum((1 + m) * v * t ** (m - 1) for m, v in zip(harmonics, h))
        bound = max(abs(z).b, abs(w).b) * interval("1.0006")
        largest = max(largest, bound)
    assert largest < interval("1.58")
    print("Uniform upper bound for both projected moduli:", float(largest.b))


def native(path):
    record = json.loads(path.read_text(), parse_float=str)
    x = [interval(str(v)) for v in record["x"]]
    d = record["degree"]
    # Enclose the input trigonometric polynomial on the whole angle circle.
    best = interval(10)
    for j in range(512):
        theta = 2 * iv.pi * interval([j, j + 1]) / 512
        s = x[0] + sum(
            x[m] * iv.cos(m * theta) + x[d + m] * iv.sin(m * theta)
            for m in range(1, d + 1)
        )
        best = min(best, s.a)
    mid, half = interval("-.1445"), interval(".2155")
    offset = (1 - mid / half) / (1 + mid / half)
    e = iv.exp(2 * best / half) * offset
    shift = mid + half * (e - 1) / (e + 1)
    enclosure = interval(str(record["inner"])) + min(0, shift.a)
    assert enclosure > interval("1.58")
    print(path.name, "uniform free disk radius at least", float(enclosure.a))


if __name__ == "__main__":
    wall()
    native(Path(__file__).with_name("counterexample_asymmetric_native_choice.json"))
