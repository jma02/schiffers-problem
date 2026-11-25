"""Check strict shell spectral counts for cubes with rational relative thickness."""
from fractions import Fraction
from itertools import permutations
from math import isqrt


def active_modes(level, eta):
    lower = level * (1 - eta) ** 2
    upper = level * (1 + eta) ** 2
    max_index = isqrt(upper.numerator // upper.denominator)
    hits = []
    for a in range(1, max_index + 1):
        for b in range(a, max_index + 1):
            pair = a*a + b*b
            residual = int(upper) - pair
            if residual < b*b:
                break
            low_c = max(b, isqrt(max(0, int(lower) - pair)))
            high_c = isqrt(residual)
            for c in range(low_c, high_c + 1):
                if lower < pair + c*c < upper:
                    hits.extend(sorted(set(permutations((a, b, c)))))
    return sorted(hits)


if __name__ == "__main__":
    for exponent in range(7):
        level = 3 * 4**exponent
        eta = Fraction(1, 8*level)
        hits = active_modes(level, eta)
        assert hits == [(2**exponent,) * 3]
        # k^2 L^2=pi^2*level < 10*level gives a rational Hardy check.
        assert 40 * level * eta**2 < 1
        print(f"level {level:5d}, eta {str(eta):>7s}, multiplicity {len(hits)}")
    level = 6
    hits = active_modes(level, Fraction(1, 8*level))
    assert len(hits) == 3 and set(hits) == set(permutations((1, 1, 2)))
    print("level 6, multiplicity 3; shell count permits ambiguity")
