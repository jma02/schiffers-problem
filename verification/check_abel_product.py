"""Certify the two-required-region bound at cutoffs 5 through 59.

Write z = 2s/N and let a be the first region's share of N-2s.
The two normalized effective budgets are a(1-z) and (1-a)(1-z).
The product bound is symmetric in a and 1-a. Each factor of a summand
is affine in z and increasing in its own budget share. Its maximum
on a rectangle therefore occurs at one of two corners. The binary
bound decreases in z. Either inequality may certify a whole rectangle.
All comparisons below use integers after clearing the denominators.
"""

from math import comb


def largest_factor(share, shift, cutoff, denominator, z_index):
    """Return the largest factor, multiplied by 2s times denominator squared."""
    intercept = 2 * cutoff * share
    slope = shift * denominator - intercept
    endpoint = z_index + 1 if slope > 0 else z_index
    return intercept * denominator + slope * endpoint


def check_cutoff(cutoff):
    shifts = [0, 1, 2, 4] + [2 * i for i in range(4, cutoff + 1)]
    coefficients = [
        comb(cutoff, i) * (2 if i == 1 or i == cutoff - 1 else 1)
        for i in range(cutoff + 1)
    ]
    # A triple (n,i,j) describes [i/n,(i+1)/n] times [j/n,(j+1)/n].
    # By symmetry only the half with a at most 1/2 is needed.
    pending = [(2, 0, 0), (2, 0, 1)]
    visited = 0
    deepest = 0
    while pending:
        denominator, a_index, z_index = pending.pop()
        visited += 1
        depth = denominator.bit_length() - 1
        deepest = max(deepest, depth)

        # B(N-2s,s) <= [N-2s+(s+1)/2]^s/s! by padding subsets and AM-GM.
        binary_denominator = 4 * cutoff * denominator
        binary_numerator = binary_denominator - (3 * cutoff - 1) * z_index
        if 3 * binary_numerator**cutoff <= binary_denominator**cutoff:
            continue

        factor_denominator = 2 * cutoff * denominator**2
        product = 0
        for i in range(1, cutoff):
            j = cutoff - i
            left = largest_factor(
                a_index + 1, shifts[i], cutoff, denominator, z_index
            )
            right = largest_factor(
                denominator - a_index, shifts[j], cutoff, denominator, z_index
            )
            product += coefficients[i] * left**i * right**j
        # The common coefficient is 1/4. A rank-one factor doubles it.
        if 3 * product <= 4 * factor_denominator**cutoff:
            continue

        if depth >= 10:
            raise AssertionError((cutoff, denominator, a_index, z_index))
        for horizontal in (0, 1):
            for vertical in (0, 1):
                pending.append(
                    (2 * denominator, 2 * a_index + horizontal, 2 * z_index + vertical)
                )
    return visited, deepest


if __name__ == "__main__":
    results = [check_cutoff(cutoff) for cutoff in range(5, 60)]
    print(
        f"Certified {len(results)} cutoffs on {sum(n for n, _ in results)} rectangles. "
        f"Maximum dyadic depth was {max(d for _, d in results)}."
    )
