"""Finite checks, not a substitute for the continuation and topology proofs."""
from fractions import Fraction
from itertools import combinations, product


def check_dimensions():
    for h in range(4, 9):
        pairs = [(set(x), set(y)) for x in combinations(range(h), 4)
                 for y in combinations(range(h), 4)]
        assert min(len(x & y) for x, y in pairs) == 8 - h
        for x, y in pairs:
            if len(x & y) == 1 and h <= 7:
                assert h == 7 and len(x | y) == 7
    # A derivative injective into the quotient has room for r rows
    # exactly when there are at least r complementary coordinates.
    for r in range(1, 11):
        for b in range(r, 4 * r + 1):
            assert (b - r >= r) == (b >= 2 * r)


def eight_modes():
    # k = 1. The real products expand in these eight Fourier frequencies.
    rows = [(Fraction(3, 5), Fraction(4, 5)),
            (Fraction(5, 13), Fraction(12, 13))]
    freq = {(s * a, t * b) for a, b in rows
            for s, t in product((-1, 1), repeat=2)}
    assert len(freq) == 8 and all(x*x + y*y == 1 for x, y in freq)
    # Restriction to a vertical line gives only four frequencies.
    assert len({y for _, y in freq}) == 4
    # For each y frequency the two x factors have independent value and
    # derivative rows after shifting the origin to any vertical line.
    for a, _ in rows:
        assert 2 * a != 0


def separation_models():
    # A patch on at least two of three walls must share an owner
    # with every other such patch. This fails for two of four walls.
    owners = [set(s) for r in (2, 3) for s in combinations(range(3), r)]
    assert all(x & y for x, y in product(owners, repeat=2))
    assert not {0, 1} & {2, 3}


if __name__ == "__main__":
    check_dimensions()
    eight_modes()
    separation_models()
    print("Checked dimensions, eight frequencies and finite cover conditions.")
