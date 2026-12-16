"""Exact algebra for two-waves-at-a-square-root-branch.md. Python 3."""
from fractions import Fraction as Q
from math import factorial, prod


def check_ratios():
    # Ratio of the Taylor products at nu+s and nu in (10).
    for n in [2, 7, 11, 24]:
        for g in (Q(-2, 5), Q(3, 4)):
            eps = Q(1, 13)
            nu = n + eps

            def product(m):
                return prod(g / (j * (nu + m - n - j)) for j in range(1, m + 1))

            for s in range(1, 11):
                exact = product(n + s) / product(n)
                shifted = g**s * factorial(n) / factorial(n + s)
                shifted /= prod(j + eps for j in range(n, n + s))
                assert exact == shifted

    # Leading terms of the integrated resolvent difference.
    for r in [Q(i, j) for i in range(1, 12) for j in range(1, 8)]:
        for lam in [Q(-1), Q(1, 4), Q(13, 17)]:
            g = Q(7, 5)
            low = (-(r + g) + (1 + g)) * (lam - 1)
            high = lam - 1
            assert low + high == (2 - r) * (lam - 1)


def check_half_orders():
    # At J_u=0 expand J_(u+m)/J_(u+1) in powers of 1/x.
    count = 0
    for twice_u in range(-41, 42, 2):
        prev, cur = [], [1]
        for m in range(1, 42):
            assert len(cur) == m
            assert cur[-1] == prod(twice_u + 2*j for j in range(1, m))
            assert cur[-1] != 0
            step = [0] + [(twice_u + 2*m)*x for x in cur]
            for i, val in enumerate(prev):
                step[i] -= val
            prev, cur = cur, step
            count += 1
    print(count, "signed half-order recurrence checks")


def check_geometry():
    def G(z):
        return Q(9, 32) + Q(155, 96)*z + z*z*Q(1, 16)

    def D(z):
        return Q(155, 96) + z*Q(1, 8)

    assert Q(155, 96) > 1 + Q(9, 32) + Q(1, 16)
    assert G(-1) == Q(-61, 48) and G(Q(-1, 3)) == Q(-1, 4)
    assert G(-3) == -4 and D(-3) > 0
    z, v = Q(-1, 3), Q(-1, 4)
    slope = (v/z)**2 * D(1/z) / D(z)
    assert slope == Q(1071, 2416) and -1/v**2 == -16
    assert 1 + 1/(4*v) == 0 and -1/(4*v**2) == -4
    print("relative slope", slope, "with a simple zero in the fractional power")


if __name__ == "__main__":
    check_ratios()
    check_half_orders()
    check_geometry()
    print("Square-root checks passed.")
