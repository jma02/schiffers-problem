"""Finite checks for odd-rotations-of-the-first-pattern.md.

Uses Python 3 only. Exercises the ownership count, angular characters
and the Bessel-series lower bound used in the heptagon example.
"""

from cmath import exp
from fractions import Fraction
from math import pi


def ownership(n):
    full = (1 << n) - 1
    smallest = n
    witness = None
    for missing in range(1 << n):
        shift = ((missing << 1) & full) | (missing >> (n-1))
        if missing & shift:
            continue
        size = n - missing.bit_count()
        if size < smallest:
            smallest = size
            witness = missing
    assert smallest == (n+1)//2
    if n % 2:
        assert 2*smallest > n
    else:
        assert not (witness & (full ^ witness)) and 2*smallest == n
        assert ((witness << 1) & full) | (witness >> (n-1)) == full ^ witness


def angular(n):
    m = n//2
    assert n % 2
    weights = [exp(-2j*pi*m*h/n) for h in range(n)]
    for l in range(-2*n, 2*n+1):
        value = sum(weights[h]*exp(2j*pi*l*h/n) for h in range(n))/n
        assert abs(value-int((l-m) % n == 0)) < 2e-13
    modes = sorted(abs(l) for l in range(-2*n, 2*n+1) if (l-m) % n == 0)
    assert modes[:2] == [m, m+1]
    # The two orbits correspond to even and odd residues modulo 2n.
    orbit = {(2*h) % (2*n) for h in range(n)}
    assert orbit.isdisjoint({(a+n) % (2*n) for a in orbit})


if __name__ == "__main__":
    for n in range(3, 20):
        ownership(n)
        if n % 2:
            angular(n)
    t = Fraction(25, 4)
    lower = 1-t/5+t*t/60-t**3/1260
    assert lower > 0 and 14*14 < 4*84
    print("Verified ownership counts through order 19 and odd characters.")
    print("Normalized J_4 lower bound through x=5:", lower)
