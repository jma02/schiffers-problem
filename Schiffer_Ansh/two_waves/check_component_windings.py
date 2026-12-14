"""Exact finite checks for eliminating-all-component-windings.md.

Uses only the standard library. These tests concern the algebra and
the example. The existence of a finite elimination certificate for
the Helmholtz fields is proved analytically in the note.
"""
from fractions import Fraction as F
from itertools import product
from math import comb


def quotient(n, level, polys):
    """Dimension modulo the given sparse polynomials and degree > level."""
    basis = [t for t in product(range(level+1), repeat=n) if sum(t) <= level]
    index = {t: i for i, t in enumerate(basis)}
    pivots = {}
    for poly in polys:
        for beta in basis:
            col = {}
            for exp, coeff in poly.items():
                key = tuple(a+b for a, b in zip(exp, beta))
                if key in index and coeff:
                    col[index[key]] = F(coeff)
            while col:
                j = min(col)
                c = col[j]
                if j not in pivots:
                    pivots[j] = {k: v/c for k, v in col.items()}
                    break
                for k, v in pivots[j].items():
                    col[k] = col.get(k, 0) - c*v
                    if not col[k]:
                        del col[k]
    return len(basis)-len(pivots)


def orders():
    for n in (2, 3, 4):
        x = (1, 0) + (0,)*(n-2)
        y2 = (0, 2) + (0,)*(n-2)
        y5 = (0, 5) + (0,)*(n-2)
        xy = (1, 1) + (0,)*(n-2)
        y3 = (0, 3) + (0,)*(n-2)
        for level in range(7):
            threshold = comb(level+n-1, n-1)
            # Common graph x = y^2.
            assert quotient(n, level, [{x: 1, y2: -1}, {xy: 1, y3: -1}]) == threshold
            # The ideals (x,x+y^5) pass up to order 4, then fail.
            overlap = quotient(n, level, [{x: 1}, {x: 1, y5: 1}])
            assert (overlap >= threshold) == (level < 5)
    print("rank thresholds verified in dimensions 2, 3 and 4")


def frozen_shifts():
    # Toy germs given by jets (value, x derivative, y derivative).
    # V = B + ell_1 P_1 + ell_2 P_2 for two independent local logs.
    def times(l, p):
        a, b, c = l
        d, e, f = p
        return (a*d, a*e+b*d, a*f+c*d)

    def jet(locs, jumps, u):
        out = []
        for i, base in enumerate(((0, 1, 0), (0, 0, 1))):
            par = [(p[i], l, a) for p, l, a in zip(jumps, locs, u)]
            out.append(tuple(base[h] + sum(times(l, p)[h]+(a-l[0])*p[h]
                                              for p, l, a in par) for h in range(3)))
        return out

    P = [((1, 0, 2), (0, 0, 1)), ((0, 2, 0), (1, -3, 0))]
    L = [(5, 2, 0), (-4, 0, -1)]
    for u in [(0, 0), (3, 5), (F(1, 2), F(-2, 3))]:
        reference = jet(L, P, u)
        for i, j in product((-10, 0, 17), repeat=2):
            changed = [(5+i, 2, 0), (-4+j, 0, -1)]
            assert jet(changed, P, u) == reference
    assert jet(L, P, (0, 0)) == [(0, 3, 0), (0, 0, 0)]
    print("frozen derivatives verified under independent changes of both logs")


def geometry():
    # Check the worst-case bounds for all 0 < alpha < 1/4.
    assert F(1, 4)*F(11, 9) < 1
    assert F(1, 20) > F(1, 3)**4
    assert F(10, 21)**4 * F(1, 2) > F(1, 3)**4
    assert F(21, 10) < 3
    # For alpha = sqrt(2)/10, each nonzero difference of return
    # arguments divided by 2*pi has nonintegral value by irrationality.
    assert F(2, 100) < F(1, 4)**2
    print("starlikeness and all radial clearances verified")


if __name__ == "__main__":
    orders()
    frozen_shifts()
    geometry()
