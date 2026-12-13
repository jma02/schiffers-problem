"""Exact arithmetic and finite checks accompanying the rotation argument."""
from fractions import Fraction
from math import comb


def signs_at_ten(ell):
    # Sign of J_(ell+1/2)(10). Remove the positive leading factor.
    term = partial = Fraction(1)
    for p in range(1, 100):
        prev = partial
        ratio = Fraction(50, p * (2 * ell + 1 + 2 * p))
        term *= -ratio
        partial += term
        if ratio < 1 and partial * prev > 0:
            return 1 if partial > 0 else -1
    raise ArithmeticError("too few terms")


def example():
    # Counts for ell and ell-1 differ by zero or one, by strict interlacing.
    counts = [3]  # positive zeros of J_(1/2) below 10 are pi, 2pi, 3pi
    for ell in range(1, 7):
        old = counts[-1]
        counts.append(old if (-1)**old == signs_at_ten(ell) else old - 1)
    assert counts == [3, 2, 2, 1, 1, 1, 0]
    dim = sum(comb(l + 3 - 3, 3 - 3) * m for l, m in enumerate(counts))
    b = dim // 3
    assert dim == 10 and b == 3
    # The sharp inequality requires order at least 12 here.
    N = 192
    assert N // 2**(b+1) == 12 and counts[6] == 0
    assert N // 2**b == 24
    print("3D kR=10:", counts, "A =", dim, "B =", b, "N =", N)


def owners():
    for n in range(4, 19, 2):
        mask = (1 << n) - 1
        for missing in range(mask + 1):
            def rotate(j):
                return ((missing << j) & mask) | (missing >> (n-j))
            if missing & (rotate(1) | rotate(2)):
                continue
            assert missing.bit_count() <= n // 3
    print("Ownership bounds checked at even orders 4 through 18")


def threshold():
    for b in range(8):
        for cutoff in range(2, 25):
            start = (2**(b+1)) * cutoff
            for n in range(start, start+512):
                twos = n & -n
                if twos >= 2**(b+1):
                    assert n // 2**(b+1) >= cutoff
                    order = n // 2**b
                    assert order % 2 == 0
                else:
                    odd = n // twos
                    assert odd % 2 == 1 and odd >= max(3, cutoff)
    print("Sufficient order and subgroup arithmetic checked")


if __name__ == "__main__":
    owners()
    threshold()
    example()
