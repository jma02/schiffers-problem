"""Check the two-required-region product at cutoffs 5 through 11.

Set a = (1-u)/2 and z = 8q/(5s), for 0 <= u,q <= 1. Symmetry makes
the product bound a polynomial in b = u^2 and q. Its maximum is at
most its largest coefficient in the tensor Bernstein basis on [0,1]^2.
"""

from collections import defaultdict
from fractions import Fraction
from math import comb


def rank_shift(rank):
    if rank <= 3:
        return (0, 1, 2, 4)[rank]
    return 2 * rank


def factor(cutoff, rank, sign):
    """Coefficients in u,y after q = y/(1+y) and scaling by 10s^2(1+y)."""
    constant = 5 * cutoff**2
    endpoint = constant - 8 * cutoff
    return {
        (0, 0): constant,
        (1, 0): sign * constant,
        (0, 1): endpoint + 8 * rank_shift(rank),
        (1, 1): sign * endpoint,
    }


def multiply(polynomial, linear_factor):
    result = defaultdict(int)
    for (i, j), coefficient in polynomial.items():
        for (k, l), multiplier in linear_factor.items():
            result[i + k, j + l] += coefficient * multiplier
    return result


def largest_coefficient(cutoff):
    product = defaultdict(int)
    for rank in range(1, cutoff):
        other = cutoff - rank
        weight = comb(cutoff, rank)
        if rank == 1 or other == 1:
            weight *= 2
        term = {(0, 0): weight}
        for count, sign in ((rank, -1), (other, 1)):
            linear_factor = factor(cutoff, count, sign)
            for _ in range(count):
                term = multiply(term, linear_factor)
        for powers, coefficient in term.items():
            product[powers] += coefficient

    if any(i % 2 and value for (i, _), value in product.items()):
        raise AssertionError(f"Odd power of u at cutoff {cutoff}")

    # With b = v/(1+v), the monomial b^k acquires numerator
    # v^k(1+v)^(degree-k). Divide by the two binomial normalizations
    # to recover the Bernstein coefficient from each numerator coefficient.
    degree = cutoff // 2
    scale = (10 * cutoff**2) ** cutoff
    largest = Fraction(0)
    for n in range(degree + 1):
        for m in range(cutoff + 1):
            numerator = sum(
                product[2 * k, m] * comb(degree - k, n - k)
                for k in range(n + 1)
            )
            denominator = scale * comb(degree, n) * comb(cutoff, m)
            largest = max(largest, Fraction(numerator, denominator))
    return largest


if __name__ == "__main__":
    for cutoff in range(5, 12):
        largest = largest_coefficient(cutoff)
        if largest > Fraction(21, 16):
            raise AssertionError((cutoff, largest))
        print(f"{cutoff:2d}  {largest}")
