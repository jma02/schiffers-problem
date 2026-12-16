"""Tests for two-bounded-rows-near-the-crossing.md (standard library).

The coefficient checks use exact rational arithmetic. They do not certify
the circular radii, which have separate interval checks.
"""
from fractions import Fraction as F
from itertools import combinations, product
from cmath import exp
from math import pi


def det(x, y):
    return x[0]*y[1]-x[1]*y[0]


def check_coefficients():
    # Real matrices are sufficient here. The proof works over C.
    labels = (1, -1, 20, -20)
    lam = F(3, 4)
    qa = (F(2), F(2), F(-3), F(-3))
    qb = (F(5), F(5), F(7), F(7))
    mult = [s*lam**m for s, m in zip(qa, labels)]
    count = single = 0
    for row in product(range(-1, 2), repeat=8):
        T = list(zip(row[:4], row[4:]))
        minors = {(j, k): det(T[j], T[k]) for j, k in combinations(range(4), 2)}
        if not any(minors.values()):
            continue
        coeffs = {}
        for (j, k), minor in minors.items():
            power = labels[j]+labels[k]
            coeffs[power] = (coeffs.get(power, 0)
                             + minor*qb[j]*qb[k]*(mult[k]/qb[k]-mult[j]/qb[j]))
        nonzero = {k for k, v in coeffs.items() if v}
        assert nonzero and nonzero <= {-21, -19, 0, 19, 21}
        if nonzero == {0}:
            single += 1
            assert (not any(row[i] for i in (0, 1, 4, 5))
                    or not any(row[i] for i in (2, 3, 6, 7)))
        # Multiply out B,A directly at several nonzero arguments.
        if count % 37 == 0:
            for t in (F(1), F(4, 3), F(-3, 2)):
                def image(weights):
                    return [sum(T[j][i]*weights[j]*t**labels[j]
                                for j in range(4)) for i in (0, 1)]
                assert det(image(qb), image(mult)) == sum(
                    v*t**k for k, v in coeffs.items())
        count += 1
    assert count > 5000 and single > 0
    print("Rank-two examples:", count, "single orders:", single)
    # Two sine rows: B itself vanishes at z/b=1. A bad angle may
    # be excluded even though its other radii are usable.
    def B(t):
        return [qb[j]*(t**labels[j]-t**(-labels[j])) for j in (0, 2)]
    def A(t):
        return [qa[j]*((lam*t)**labels[j]-(lam*t)**(-labels[j]))
                for j in (0, 2)]
    assert det(B(F(1)), A(F(1))) == 0
    assert det(B(F(6, 5)), A(F(6, 5))) != 0
    assert abs(det(B(exp(.3j)), A(exp(.3j)))) > 1


def check_shift():
    for o in (3+8j, -5-2j):
        for j in range(13):
            e = exp(2j*pi*j/13)
            for h in (.04, .001, .00002):
                s = .45
                x = s-2*h
                probe = o+x*e
                for k in range(96):
                    source = o+e*(s+.99*h*exp(2j*pi*k/96))
                    if abs(source-o) < s:
                        continue
                    z = source-probe
                    value = (z*e.conjugate()).real / abs(z)**2
                    rhs = (abs(source-o)**2-x*x)/(2*x*abs(z)**2)-1/(2*x)
                    assert value >= 1/(9*h)
                    assert abs(value-rhs) < 1e-8*value
    print("Translated and rotated radial inequalities checked")


if __name__ == "__main__":
    check_coefficients()
    check_shift()
