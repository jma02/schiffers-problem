"""Finite checks for all-regular-polynomial-lemniscates.md.

Use only the standard library. These are algebra and coordinate checks.
They do not establish the analytic continuation or the mean estimates.
"""
from cmath import exp, log
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial, pi


def roots(v, n):
    return [exp((log(v)+2j*pi*h)/n) for h in range(n)]


def check_contacts():
    # P(z)=z^n-c. When |c|>1 there are n disjoint components from
    # pulling back the level disk by the n separate inverse branches.
    # For |c|<1 the boundary is connected. At |tau|=1 all orderings
    # must permit the physical choice of the other root.
    count = 0
    for n in range(2, 7):
        for c in (0.5+0.25j, -1.75+0.4j):
            for phi in (0.1, 0.72, 2.16, -1.94):
                tau = exp(1j*phi)
                z = roots(tau+c, n)
                w = roots(1/tau+c.conjugate(), n)
                for reordering in permutations(w):
                    matches = [j for j, y in enumerate(reordering)
                               if abs(y-z[0].conjugate()) < 1e-9]
                    assert len(matches) == 1
                    y = reordering[matches[0]]
                    assert abs((z[0]**n-c)*(y**n-c.conjugate())-1) < 1e-10
                    count += 1
    print(count, "physical branch choices passed")


def check_multiple_roots():
    # P(z)=(z^n-c)^m. Each of the n roots has multiplicity m.
    # Large roots above T^n-c and its m-th root-of-unity multiples
    # have ratio asymptotic to a root of unity. Finite roots have
    # distance O(|T|^-n) and derivative O(|T|^(-n-1)).
    cases = 0
    c = 1.25-0.63j
    for n, m in product((2, 3, 4), (1, 2, 3)):
        for t in (5, 9, 15):
            T = t*exp(0.17j)
            p = T**n-c
            for unity in roots(1, m):
                for z in roots(c+unity*p, n):
                    assert abs(((z**n-c)/p)**m-1) < 1e-10
                    w = min(roots(unity, n), key=lambda v: abs(z/T-v))
                    assert abs(z-w*T)*t**(n-1) < 10
                for y in roots(c.conjugate()+unity/p, n):
                    assert abs(((y**n-c.conjugate())*p)**m-1) < 1e-8
                    assert min(abs(y-u) for u in roots(c.conjugate(), n))*t**n < 2
                    dy = -unity*T**(n-1)/(y**(n-1)*p**2)
                    assert abs(dy)*t**(n+1) < 3
                    cases += 1
    print(cases, "finite-coordinate root and derivative checks passed")


def check_endpoint_estimate():
    # P(T)/P(S) is independent of how roots above P(T),P(S) were
    # reached. In this exact real specialization check the factor
    # (T-S) and the logarithmic order at a multiple-root end.
    cases = 0
    for n, m, t in product(range(2, 8), range(1, 5), (30, 300, 3000)):
        c = Q(11, 4)
        T, S = Q(t), Q(t)+Q(2, 3)
        big, small = S**n-c, T**n-c
        numerator = ((S-T)*sum(S**i*T**(n-1-i) for i in range(n))
                     * sum(big**i*small**(m-1-i) for i in range(m)))
        assert numerator == big**m-small**m
        assert 0 < 1-(small/big)**m <= 2*m*n*(S-T)/T
        cases += 1
    print(cases, "exact endpoint product estimates passed")


def check_multiplier():
    cases = 0
    for n, j, k in product(range(2, 9), range(1, 10), (0.4, 1.6)):
        d = exp(0.31j)
        p = k*k/4
        A, B = 0.5j*k*d, 0.5j*k*d.conjugate()
        h = 0.4-0.7j
        for w in roots(1, n):
            coefficient = (-p*w*h)**j/(factorial(j)*factorial(j-1))
            integrated = coefficient*factorial(j-1)/A**j
            assert abs(integrated-(B*w*h)**j/factorial(j)) < 1e-12
            cases += 1
    print(cases, "large-coordinate exponential multipliers passed")


if __name__ == "__main__":
    check_contacts()
    check_multiple_roots()
    check_endpoint_estimate()
    check_multiplier()
