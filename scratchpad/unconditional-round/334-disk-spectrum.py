"""Certify the unit disk's Dirichlet spectrum through wavenumber 53.

Run with python3 334-disk-spectrum.py. Only standard-library integer and
rational arithmetic enters the checks. Indices of eigenvalues start at one.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache


LIMIT = 53


@lru_cache(maxsize=None)
def bessel_sign(order, x):
    """Sign of J_order(x), for x positive rational, by an alternating bound."""
    p, q = x.as_integer_ratio()
    if p <= 0:
        raise ValueError("Bessel argument must be positive")

    # Normalize by the positive factor order! (2/x)^order. The nth
    # partial sum has positive common denominator
    # (4q²)^n n! (order+n)!/order!. Its numerator obeys this recurrence.
    p_squared = p * p
    scale = 4 * q * q
    numerator = 1
    power = 1
    for n in range(1, 257):
        previous = numerator
        power *= -p_squared
        numerator = scale * n * (order + n) * numerator + power
        # From term n on the magnitudes decrease to zero. The true value
        # then lies between the (n-1)st and nth partial sums.
        if p_squared <= scale * (n + 1) * (order + n + 1):
            if previous > 0 and numerator > 0:
                return 1
            if previous < 0 and numerator < 0:
                return -1
    raise ArithmeticError(f"uncertified sign at order {order}, x={x}")


@dataclass
class Root:
    order: int
    radial: int
    low: Fraction
    high: Fraction
    left_sign: int

    def bisect(self):
        middle = (self.low + self.high) / 2
        if bessel_sign(self.order, middle) == self.left_sign:
            self.low = middle
        else:
            self.high = middle


def root_brackets():
    # In the unit disk the radial Dirichlet quotient in angular order m
    # strictly exceeds m², by its centrifugal term m²/r² and positive
    # radial energy. Thus J_m has no positive zero through m, and orders
    # >= LIMIT have no levels through LIMIT. J_0 has no zero on [0,1]:
    # its alternating series there is >= 1-x²/4.
    #
    # On [1, LIMIT], v=sqrt(x) J_m(x) solves -v''=q(x)v with
    # q(x)=1+(1/4-m²)/x² <= 5/4. Between any two zeros, integration
    # by parts and interval Poincare imply their spacing >= pi/sqrt(5/4)
    # > 1. All positive zeros are simple by ODE uniqueness. Each unit
    # step with opposite endpoint signs therefore has exactly one zero;
    # equal signs exclude all zeros in the step.
    roots = []
    for m in range(LIMIT):
        start = max(1, m)
        left_sign = bessel_sign(m, start)
        assert left_sign == 1
        radial = 0
        for right in range(start + 1, LIMIT + 1):
            right_sign = bessel_sign(m, right)
            if left_sign != right_sign:
                radial += 1
                roots.append(Root(m, radial, Fraction(right - 1),
                                  Fraction(right), left_sign))
            left_sign = right_sign

    # Certify the complete ordering, even between nonadjacent angular
    # orders. This separates different radial/angular labels without
    # assuming numerical root indices or invoking Bourget's hypothesis.
    for depth in range(32):
        roots.sort(key=lambda root: root.low)
        overlaps = set()
        for i in range(1, len(roots)):
            if roots[i - 1].high >= roots[i].low:
                overlaps.update((i - 1, i))
        if not overlaps:
            return roots, depth
        for i in overlaps:
            roots[i].bisect()
    raise ArithmeticError("unable to separate all root brackets")


def check_sector_comparisons(roots):
    by_label = {(r.order, r.radial): r for r in roots}
    # The orderings certify the third levels on the circular-sector
    # candidates. The two spacings control the annular-sector alternative.
    comparisons = [((3, 1), (1, 2)), ((4, 1), (2, 2)),
                   ((3, 2), (6, 1)), ((4, 2), (8, 1))]
    for small, large in comparisons:
        assert by_label[small].high < by_label[large].low
    for m in (3, 4):
        first = by_label[m, 1]
        second = by_label[m, 2]
        while second.high - first.low >= 4:
            if second.low - first.high >= 4:
                raise ArithmeticError(f"false spacing claim at order {m}")
            first.bisect()
            second.bisect()
        assert second.high - first.low < 4
    print("Sector comparisons passed. Certified open intervals:")
    for label in sorted({key for pair in comparisons for key in pair}):
        root = by_label[label]
        print(f"  j{label} in ({root.low}, {root.high})")


def main():
    if not __debug__:
        raise RuntimeError("run without -O so all certificate checks are enabled")
    roots, max_depth = root_brackets()
    next_index = 1
    exceptions = []
    for root in roots:
        m, n = root.order, root.radial
        multiplicity = 1 if m == 0 else 2
        # An eigenfunction at a nonradial doublet is one rotated angular
        # sinusoid times J_m. Its 2m sectors each have n radial bands.
        nodal_domains = n if m == 0 else 2 * m * n
        for index in range(next_index, next_index + multiplicity):
            if index >= 6 and index % 3 == 0:
                b = index // 3
                if nodal_domains >= 2 * b:
                    exceptions.append((b, m, n, nodal_domains))
        next_index += multiplicity
    assert (len(roots), next_index - 1) == (346, 675)
    assert exceptions == [(4, 4, 1, 8), (6, 3, 2, 12), (8, 4, 2, 16)]
    print(f"Through r={LIMIT}: {len(roots)} separated positive roots, "
          f"{next_index - 1} eigenvalues with multiplicity. "
          f"Ordering required at most {max_depth} dyadic bisections.")
    print(f"Tested every 3b-th level for 2 <= b <= {(next_index - 1)//3}.")
    print("Nodal count >= 2b only at (b, angular order, radial index, count):")
    for row in exceptions:
        print(" ", row)
    check_sector_comparisons(roots)


if __name__ == "__main__":
    main()
