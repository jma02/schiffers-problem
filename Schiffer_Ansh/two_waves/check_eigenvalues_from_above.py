"""Algebraic checks for hidden-eigenvalues-from-above.md. No obstacle data."""
from fractions import Fraction as F
from itertools import product


def pairing(mat, x, y):
    return sum(a*b*c for row, a in zip(mat, x) for b, c in zip(row, y))


def projection():
    # First two coordinates are tested cavity modes, one below and one at k^2.
    # The third and fourth model a field beyond the cavity.
    for t, b in product((1, 2, 5), (-3, 1, 4)):
        A = ((-t,0,t,0), (0,0,1,-1), (t,1,-t,0), (0,-1,0,0))
        u, p = (1,b,1,1), (1,b,0,0)
        res = tuple(x-y for x, y in zip(u, p))
        assert pairing(A, u, u) == 0
        assert pairing(A, u, (1,0,0,0)) == pairing(A, u, (0,1,0,0)) == 0
        assert pairing(A, res, res) == pairing(A, p, p) == -t


def localization():
    # (11) with k^2=5 and spectral gap 2, independent of the projection sign.
    for x in product(range(-2, 3), repeat=4):
        q = sum((lam-5)*a*a for lam, a in zip((1,5,7,11), x))
        assert q >= 2*sum(a*a for a in x) - 7*sum(a*a for a in x[:2])
    # On (0,1), w=x(1-x). The cutoff slope is 1/e on two short bands.
    # Integrate w^2 times the squared slope exactly.
    def primitive(x):
        return x**3/3-x**4/2+x**5/5
    for n in (8, 16, 64, 512):
        e = F(1,n)
        error = 2*(primitive(2*e) - primitive(e))/e**2
        assert 0 < error < 5*e


def rectangles():
    # Square of side pi*s. k^2=5 is a double eigenvalue at s=1.
    def spectrum(s):
        return sorted((j*j+l*l)/s**2 for j,l in product(range(1,6), repeat=2))
    def gap(s):
        return min(x-5 for x in spectrum(s) if x > 5)
    assert spectrum(F(1))[:4] == [2,5,5,8]
    assert gap(F(1)) == 3
    for n in (10, 100, 1000, 10000):
        less, more = 1-F(1,n), 1+F(1,n)
        assert 0 < gap(less) < F(12,n)
        assert gap(more) > 1
        print(n, float(gap(less)), float(gap(more)))


if __name__ == "__main__":
    projection()
    localization()
    rectangles()
    print("projection, localization and spectral gaps checked")
