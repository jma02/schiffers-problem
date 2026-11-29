"""Exclude reciprocal-real nodes throughout the certified inward-host parameter annulus."""

from counterexample_exponential_end_access import C, expi, iv, num, q_coeffs
from counterexample_inward_parameter_barrier import PIVOTS
from fractions import Fraction


def frontier_cap(first, last):
    # Each verified chord subtends <1 degree, and its radius never exceeds
    # the greater endpoint radius. Take the maximum of the knot interpolant
    # within one degree of the angular cell, on all relevant period copies.
    caps = []
    pivots = [(Fraction(r), Fraction(a)) for r, a in PIVOTS]
    for (r, a), (s, b) in zip(pivots, pivots[1:]):
        for offset in (-360, 0, 360):
            lo = max(a, first + offset - 1)
            hi = min(b, last + offset + 1)
            if lo <= hi:
                caps.extend(r + (s - r) * (x - a) / (b - a) for x in (lo, hi))
    v = max(caps)
    return num(v.numerator) / v.denominator


def check(n_angles=180, n_radial=180):
    coeff = {j: x for j, x in q_coeffs().items() if j > 0}
    # For 1 < r <= 1.55, |Im q| <= sum |a_m| (r^m-r^-m).
    # The radial derivative of the real part of the deflated projection
    # is then positive (the deflation here is just the unit complex angle).
    r = num("1.55")
    assert sum(abs(x).b * (r**j - r ** (-j)) for j, x in coeff.items()) < iv.pi / 2
    h = num("2.03") / n_radial
    radial = []
    for k in range(n_radial):
        u = 1 + h * num([k, k + 1])
        powers = [(u**j + u ** (-j), u**j - u ** (-j)) for j in coeff]
        radial.append((u, powers))
    worst = 100.0
    checked = 0
    for i in range(n_angles):
        deg = num([i, i + 1]) * 360 / n_angles
        theta = deg * iv.pi / 180
        a = [x * expi(j * theta) for j, x in coeff.items()]
        cap = frontier_cap(
            Fraction(i * 360, n_angles), Fraction((i + 1) * 360, n_angles)
        )
        value = C(0)
        for u, powers in radial:
            if u.a > cap:
                break
            p = sum(c.real * b[0] for c, b in zip(a, powers))
            phase = sum(c.imag * b[1] for c, b in zip(a, powers))
            density = iv.exp(p) * C(
                (1 + u**-2) * iv.cos(phase), (1 - u**-2) * iv.sin(phase)
            )
            arc = value + h * num([0, 1]) * density
            if u.b >= r:
                assert abs(arc).a > 0, (i, u, arc)
                worst = min(worst, float(abs(arc).a))
                checked += 1
            value += h * density
    print(
        "Reciprocal-real test passed on",
        checked,
        "outer cells after the analytic inner collar.",
    )
    print("Least verified |z(t)-z(1/conj(t))| on these cells:", worst)


if __name__ == "__main__":
    check()
