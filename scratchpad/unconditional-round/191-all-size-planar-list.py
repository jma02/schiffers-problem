"""Evaluate the all-size planar enclosure and an integer bound on log2(list length)."""

from argparse import ArgumentParser
from fractions import Fraction
from math import ceil, floor


def enclosure(kR):
    if kR <= 0:
        raise ValueError("kR must be positive")
    a = max(Fraction(1), kR)
    c = 64 * a
    M = ceil(c**2)
    n = 16 * M
    t = 4 * n + 1
    guard = 64 * t**2

    # Disk count through two is at most 8*c^2/pi^2, below M.
    # After summing signs and the square root of the collar area, the
    # high forcing costs 2*16*6*66*c/a ahead of the geometric sum.
    assert 2 * 16 * 6 * 66 * c / a <= 2**20
    assert Fraction(3, 32) < Fraction(1, 8)
    assert 20 + 2 * M - 3 * n < -2
    assert n >= 65536 and c / n <= Fraction(1, 1024)

    # At t the combined factorial and energy bound is at most
    # 2^16*c*n^2 * [128*(c/n)^3]^n. For n>=64 the prefactor is
    # <= 2^n by induction, since (1+1/n)^3 <= 2.
    assert 2**16 * 64**3 <= 2**64 and Fraction(65, 64) ** 3 < 2
    assert c <= n and 128 * (c / n) ** 3 <= Fraction(1, 2**23)
    assert 2 * c / t < Fraction(1, 2)
    assert guard <= 5 * 10**12 * a**4

    # Use the containing square of side 2*guard and pi > 3.
    # Each of its two positive integer indices is at most floor(2G/3).
    max_depth = floor(Fraction(2 * guard, 3)) ** 2 // 3
    return guard, max_depth


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("kR", type=Fraction, nargs="?", default=Fraction(4))
    args = parser.parse_args()
    guard, depth = enclosure(args.kR)
    print(f"For kR <= {args.kR}, every rival has scaled radius below {guard:,}.")
    print(f"Binary tree depth <= {depth:,}, hence at most 2 to this power candidates.")
