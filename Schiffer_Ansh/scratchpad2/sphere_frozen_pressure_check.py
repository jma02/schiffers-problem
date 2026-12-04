"""Certify a transverse frozen-receiver crossing for two 3D Dirichlet spheres.

Run with Python 3 and python-flint. An optional compatible local wheel under
.publication/beam-validation-deps is also supported. All radii use k=1.
"""

import sys
from math import prod
from pathlib import Path

try:
    from flint import acb, arb, ctx
except ModuleNotFoundError:
    bundled = Path(__file__).resolve().parents[1] / ".publication" / "beam-validation-deps"
    sys.path.insert(0, str(bundled))
    from flint import acb, arb, ctx


def modes(radius, count):
    """Generate s_l=-conj(x h_l)/(x h_l) and its radial derivative."""
    sine, cosine = radius.sin(), radius.cos()
    hankel = acb(sine, -cosine)
    following = acb(sine / radius - cosine, -cosine / radius - sine)
    for order in range(count):
        phase = -hankel.conjugate() / hankel
        power = abs(hankel) ** 2
        yield phase, acb(0, -2) * phase / power
        hankel, following = following, ((2 * order + 3) / radius) * following - hankel


def partial_sums(radius, reference):
    value, slope = arb(0), arb(0)
    back_slope = acb(0)
    for order, ((phase, derivative), frozen) in enumerate(zip(modes(radius, len(reference)), reference)):
        weight = 2 * order + 1
        value += weight * (phase * frozen.conjugate()).imag
        slope += weight * (derivative * frozen.conjugate()).imag
        back_slope += (-1) ** order * weight * derivative
    return value, slope, back_slope


def derivative_tail(count, largest_radius):
    # Q_l=|x h_l(x)|² is an even polynomial in 1/x, by the Hankel recurrence.
    # Its third-order ODE is Q'''+4(1-l(l+1)/x²)Q'+4l(l+1)Q/x³=0.
    # With c_0=1, the coefficient of x^(-2j-2) is c_j times
    # (2j+1)(l(l+1)-j(j+1))/(2j+2). Thus all terms are nonnegative,
    # and the last is ((2l-1)!!)^2 / x^(2l).
    double_factorial = prod(range(1, 2 * count, 2))
    first = 2 * (2 * count + 1) * (largest_radius ** count / double_factorial) ** 2
    ratio = arb(2 * count + 3) / (2 * count + 1) * (largest_radius / (2 * count + 1)) ** 2
    assert ratio < 1
    return first / (1 - ratio)


def certify():
    ctx.prec = 240
    count = 50
    initial = arb(15)
    low = arb(1775450664) / 100000000
    high = arb(1775450665) / 100000000
    midpoint = (low + high) / 2
    reference = [phase for phase, _ in modes(initial, count)]
    low_value = partial_sums(low, reference)[0]
    high_value = partial_sums(high, reference)[0]
    _, slope, back_slope = partial_sums(midpoint, reference)
    tail = derivative_tail(count, arb(18))
    # The tail of T is zero at the reference radius and grows by at most
    # the integral of this derivative bound throughout [15,18].
    assert low_value + 3 * tail < 0 < high_value - 3 * tail
    # Q_l >= 1 and |Q_l'|/Q_l <= 2l/x by its positive coefficients.
    # Hence |s_l''| <= 2(2+2l/x), uniformly on the small bracket.
    lipschitz = sum((2 * order + 1) * (4 + 4 * order / initial) for order in range(count))
    error = tail + lipschitz * (high - low) / 2
    assert slope - error > 70 and slope + error < 71
    assert back_slope.real - error > 22 and back_slope.real + error < 23
    assert back_slope.imag - error > -28 and back_slope.imag + error < -27
    print(f"T at lower endpoint < {low_value + 3 * tail}")
    print(f"T at upper endpoint > {high_value - 3 * tail}")
    print(f"Tail of weighted first derivatives <= {tail}")
    print(f"Uniform bounds on bracket: 70 < T' < 71, 22 < Re B' < 23, -28 < Im B' < -27")


if __name__ == "__main__":
    certify()
