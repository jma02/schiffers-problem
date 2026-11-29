"""Exact-arithmetic Dirichlet spectral exclusion for the corrugated insertion.

Run with stock Python 3. The unscaled polar radius is 1 + shift + cos(15 theta)/100.
The accompanying note proves that its Dirichlet spectrum excludes j_{1,1}^2.
"""

from fractions import Fraction as F
from collections import defaultdict

Q = F("3.837244")
SHIFT = F("-0.00069484176068195")
RADIUS = (F(1, 200), 1 + SHIFT, F(1, 200))
TRIAL = tuple(
    map(
        F,
        (
            "0.00003490704",
            "-0.00032864523",
            "0.00521769676",
            "1",
            "0.00508136694",
            "-0.00037500442",
            "0.00004167140",
        ),
    )
)


def residual():
    # Laurent coefficients of the radial profile in w=exp(15 i theta), all positive.
    # Store integer numerators over a common denominator for each power.
    denom = 10**17
    assert all((value * denom).denominator == 1 for value in RADIUS)
    lo, mid, hi = map(int, [value * denom for value in RADIUS])
    radius_norm = sum(RADIUS)
    terms = 21
    powers = [[1]]
    for _ in range(46 + 2 * terms):
        poly = powers[-1]
        result = [0] * (len(poly) + 2)
        for i, value in enumerate(poly):
            result[i] += lo * value
            result[i + 1] += mid * value
            result[i + 2] += hi * value
        powers.append(result)
    trace = defaultdict(F)
    tail = F(0)
    for ell, amplitude in zip(range(-3, 4), TRIAL):
        p = abs(1 + 15 * ell)
        series = F(1)
        for j in range(terms):
            power = p + 2 * j
            factor = amplitude * series / denom**power
            for i, numerator in enumerate(powers[power]):
                trace[i - power + ell] += factor * numerator
            series *= -(Q**2) / (4 * (j + 1) * (p + j + 1))
        next_ratio = (Q * radius_norm) ** 2 / (4 * (terms + 1) * (p + terms + 1))
        assert next_ratio < F(1, 2)
        tail += (
            abs(amplitude * series) * radius_norm ** (p + 2 * terms) / (1 - next_ratio)
        )
    return sum(map(abs, trace.values())) + tail


def main():
    eps = residual()
    # sqrt(area)<2 as the domain is contained in the disk of radius 1.01.
    # On the disk of radius 1/2, the fundamental radial factor is at least r/2.
    assert F(1, 2) < 1 - Q**2 / 32
    # Dropping all other angular harmonics gives ||trial||^2 >= pi/128 > 1/64.
    assert eps < F("0.0000112")
    distance = Q**2 * 2 * eps / (F(1, 8) - 2 * eps)
    assert Q**2 - distance > F("3.832") ** 2 and Q**2 + distance < 16
    assert distance < F("0.00263")
    # A four-term alternating lower bound for J1(x)/(x/2), up to x=3.5.
    t = F("3.5") ** 2 / 4
    assert 1 - t / 2 + t**2 / 12 - t**3 / 144 > 0
    # The degree-ten partial sum (j=0 through 10) is an upper bound at x=3.832.
    t = F("3.832") ** 2 / 4
    coefficient = F(1)
    upper = coefficient
    for j in range(1, 11):
        coefficient *= -t / (j * (j + 1))
        upper += coefficient
    assert upper < 0
    print("Rigorous upper bound on the trial boundary residual: 0.0000112.")
    print("Restricted eigenvalue within 0.00263 of q^2.")
    print("Passed: the scaled insert has no Dirichlet eigenvalue equal to j_{1,1}^2.")


if __name__ == "__main__":
    main()
