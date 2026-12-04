"""Certify a central material guard up to a fixed electrical radius in the plane."""

from fractions import Fraction
from math import ceil

from flint import arb, ctx


def exact(x):
    return arb(x.numerator) / x.denominator


def bessel_interval(c, delta, n, kind):
    """Enclose a single real Bessel value on [c-delta,c+delta]."""
    f = getattr(c, kind)(n)
    fp = n * f / c - getattr(c, kind)(n + 1)
    M = 2 + (n + 1) / (c - delta)
    S = abs(f).max(abs(fp) / M) * (M * delta).exp()
    error = abs(fp) * delta + M*M*S*delta*delta/2
    return f + arb(0, error.upper())


def main():
    ctx.prec = 200
    x = arb(382)/100
    assert x.bessel_y(4) < x.bessel_y(3) < 0
    exceptional = sum((1 if j == 0 else 2) * (arb(1)/2 + abs(x.bessel_y(j)/x.bessel_j(j)))
                      for j in range(3))
    assert exceptional < 179
    # The second disk eigenfrequency is j_1,1 > 3.82; the first is < 3.82.
    from radial_transfer_check import angular_disk_counts
    assert angular_disk_counts("3.82") == [1, 0, 0, 0, 0]
    ratios = {}
    step = Fraction(1, 50)
    left = Fraction(7)
    worst = None
    count = 0
    while left < 64:
        right = left + step
        c, delta = exact((left+right)/2), exact(step/2)
        n = ceil(left) + 3
        weights, moduli = [], []
        for m in (n, n + 1):
            j = bessel_interval(c, delta, m, "bessel_j")
            y = bessel_interval(c, delta, m, "bessel_y")
            if m not in ratios:
                assert x.bessel_j(m) > 0
                ratios[m] = x.bessel_y(m) / x.bessel_j(m)
            norm = j**2 + y**2
            weights.append(2 * (j*y - j**2 * ratios[m]) / norm)
            moduli.append(norm.sqrt())
        cosine = 2 / (arb.pi() * exact(left) * moduli[0] * moduli[1])
        assert 0 < cosine < 1 and min(weights) > 0
        lower = weights[0].min(weights[1]) * (1-cosine) - exceptional - ceil(right)
        assert lower > 10, (left, right, lower)
        if worst is None or lower.lower() < worst:
            worst = lower.lower()
        count += 1
        left = right
    print(f"{count} closed frequency boxes on [7,64], guard k*rho=3.82.")
    print("Uniform lower bound for the signed modal sum:", worst.str(9))


if __name__ == "__main__":
    main()
