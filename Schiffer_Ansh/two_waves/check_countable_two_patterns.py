"""Deterministic small checks for the two-pattern counting proof.

No numerical estimate in this file is used as a proof of countability.
"""
from fractions import Fraction as Q
from itertools import combinations


def chart_estimate():
    # Unit sphere.  In the collar J=(1+s)^(n-1).
    for n in range(2, 25):
        for k in (Q(1, 3), Q(1), Q(12), Q(111)):
            delta = min(1 / (8*k), Q(1, 4*n))
            assert (1-delta)**(n-1) >= Q(1, 2)
            assert (1+delta)**(n-1) <= 2
            assert 16*delta**2*k**2 < 1
    # Direct test of the vertical inequality with the discrete energy.
    for m in (2, 7, 31, 57):
        a = [0]+[(i*i % 13) - 7 for i in range(1, m)]+[0]
        for mask in range(4):
            weight = [Q(1, 2) if (i+mask) % 4 else Q(2) for i in range(m)]
            mass = sum(w*x*x for w, x in zip(weight, a)) / m
            energy = m*sum(w*(x-y)**2 for w, x, y in zip(weight, a, a[1:]))
            assert mass <= 4*energy
    print('Collar comparison: 92 sphere collars and 16 vertical tests passed')


def interpolation(nodes, values, t):
    total = Q(0)
    for a, y in zip(nodes, values):
        prod = Q(1)
        for b in nodes:
            if b != a:
                prod *= Q(t-b, a-b)
        total += y*prod
    return total


def evaluation_test():
    # A pattern curve (t, t^2).  Any three distinct points affinely span.
    # Represent the same affine evaluations in different lower bases.
    tests = 0
    for lower in combinations(range(-5, 0), 3):
        for higher in combinations(range(1, 6), 3):
            values = [(t-higher[0])*(t-higher[1]) for t in lower]
            tested = [interpolation(lower, values, t) for t in higher]
            assert tested[:2] == [0, 0] and tested[2] != 0
            for s in range(-7, 9):
                assert interpolation(higher, tested, s) == interpolation(lower, values, s)
                assert interpolation(higher, [0, 0, 0], s) == 0
                tests += 1
    print(f'Affine basis changes and evaluation tests: {tests} passed')


def accumulation_test():
    # H(s)=sin(pi/s) on 0<s<2 has roots s=1/m.
    # In any interval b<s<2 for b>0 only finitely many remain.
    roots = [Q(1, m) for m in range(1, 301)]
    for j in range(1, len(roots)+1):
        assert sum(s > Q(1, j) for s in roots) == j-1
    print('300 cutoffs checked for an analytic model with boundary accumulation')


if __name__ == '__main__':
    chart_estimate()
    evaluation_test()
    accumulation_test()
