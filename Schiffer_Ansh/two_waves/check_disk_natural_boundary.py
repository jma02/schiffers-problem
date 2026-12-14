"""Checks on Section 5 of disk-arrays-against-natural-boundaries.md.

Use exact bounds and integer arithmetic. The proof of the scattering
restriction is analytic. No truncation is used to infer noncontinuation.
"""
from fractions import Fraction
from math import comb, factorial


def check_injectivity():
    # Sum n*(r/2)^n / r over ALL n, times the largest |epsilon|.
    r = Fraction(9, 8)
    bound = Fraction(1, 8) / (1 - r/2)**2
    assert bound == Fraction(32, 49) < 1
    print("uniform |F'-1| bound on radius", r, "is", bound)


def check_unbounded_tail():
    # At a root of order 2^m, use s = 1-2^(-N-1).
    # By Bernoulli's inequality each term with m <= j <= N is >= 1/2.
    for m in (1, 4, 12):
        for N in (16, 32, 64):
            partial = sum(1 - Fraction(2**j, 2**(N+1)) for j in range(m, N+1))
            assert partial >= Fraction(N-m+1, 2)
        print("tail for m =", m, "through index 64 is at least", float(partial))


def check_smooth_tail():
    # At a dyadic root of order 2^m remove the polynomial head.
    # The coefficient of (s-1)^r in the tail for b_j=2^(-j^2)
    # is bounded below by any one term, here j=r/2 >= m.
    # For r >= 8 and n=2^(r/2), falling factorial >= (n/2)^r.
    for m in (1, 4, 12):
        for r in (32, 64, 128, 256):
            j = r // 2
            n = 2**j
            assert j >= m and n >= 2*r
            term = Fraction(comb(n, r), 2**(j*j))
            assert term >= Fraction(2**(j*j-r), factorial(r))
            assert term > 2**((j//2 - r.bit_length() - 1)*r)
            # Ratio of majorants 2^(jr-j^2) for j >= r is <= 1/2.
            assert r-2*r-1 <= -1
    print("r = 256, single normalized Taylor coefficient > 2^",
          term.numerator.bit_length()-term.denominator.bit_length()-1, sep="")


if __name__ == "__main__":
    check_injectivity()
    check_unbounded_tail()
    check_smooth_tail()
