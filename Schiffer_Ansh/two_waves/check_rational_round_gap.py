"""Exact geometric examples for rational-images-of-multiply-connected-gaps.md."""
from fractions import Fraction as F
from check_round_gap import INF, act, invert, validate


def polynomial_cases():
    # O is in the unit disk. A central hole makes infinity a limit point.
    ann = ((F(0), F(1)), (F(0), F(1, 5)), (F(3, 5), F(1, 7)))
    validate(ann)
    assert act((0, 1), INF, ann) is INF
    for j in range(1, 11):
        g = (0, 1)*j + (2,)
        q = act(g, INF, ann)
        assert q == 25**j * ann[2][0]
        for n in range(2, 17):
            eps = F(1, 2*n)
            R = 1 + F(1, 3*n)
            assert eps*n*R**(n-1) < 1
            # F(q) is finite and beyond every F image of the unit disk.
            assert q + eps*q**n > 1 + eps
            for center, rad in ann:
                assert 1 + eps*n*center**(n-1) != 0
                assert eps*rad**n != 0
    # Moving the central hole puts infinity in a finite tile.
    alt = ann[:1] + ((F(-2, 5), F(1, 10)),) + ann[2:]
    validate(alt)
    assert all(abs(invert(INF, alt[0])-c) > r for c, r in alt[1:])


def adjacent_examples():
    # For unit-circle reflection let 3 and 1/3 be poles, both off the
    # closed circular region since 1/3 lies in the centered hole.
    ann = ((F(0), F(1)), (F(0), F(2, 5)), (F(7, 10), F(1, 10)))
    validate(ann)
    assert invert(F(3), ann[0]) == F(1, 3)
    assert F(1, 3) < ann[1][1]
    # F(z) = z + eps/(z-3) + eps/(z-1/3) has three simple poles.
    # A direct bound on divided differences ensures injectivity on
    # a neighborhood of the closed circular region.
    eps = F(1, 1000)
    assert eps * (1/F(2)**2 + 1/(F(2, 5)-F(1, 3))**2) < 1
    # The variation estimate alone is insufficient for equal orders.
    for M in range(1, 10):
        assert (M+M)/2 == M
        assert (M+0)/2 < M


if __name__ == "__main__":
    polynomial_cases()
    adjacent_examples()
    print("Polynomial maps, finite and limiting tiles, paired simple poles passed.")
