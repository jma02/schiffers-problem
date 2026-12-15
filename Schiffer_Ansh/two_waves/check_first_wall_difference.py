"""Exact algebra checks for first-difference-at-a-smooth-wall.md."""
from fractions import Fraction as F
import sympy as s

X, x, u, v, h, k = s.symbols("X x u v h k")
# q=x**(h-1)*(1+u*x), multiplier 1+v*x. Integrate each monomial.
def normalized(h):
    terms = 1/(X+h) + (u+v)*x/(X+h+1) + u*v*x**2/(X+h+2)
    return terms/(1+u*x)


def coeff2(z):
    return s.limit(X**2*z, X, s.oo)


assert s.cancel(coeff2(normalized(h)-(1+v*x)/X)
                + h*(1+v*x)+v*x+(1+v*x)*u*x/(1+u*x)) == 0
assert s.cancel(coeff2((1/(X+k)-1/(X+h))/(h-k))-1) == 0
print("Logarithmic derivative, common multiplier and sign verified.")

# Reproduce (10) with nontrivial shifts; terms in each list are placed
# to the right of x**j. The X arguments in products must be shifted.
S2 = [1/((X+2)*(X+1)), 3/(X+2)**2, (X+1)/(X+4)**3]
Si = [1/((X+5)*(X+1)), -1/(X+7)**2, 2/(X+6)**2]
P = []
for l in range(len(Si)):
    prod = sum(P[j].subs(X, X+l-j)*S2[l-j] for j in range(l))
    P.append(s.cancel((Si[l]-prod)/S2[0]))
    assert s.cancel(Si[l]-prod-P[l]*S2[0]) == 0
assert s.cancel(P[0]-(X+2)/(X+5)) == 0
assert [s.limit(t, X, s.oo) for t in P] == [1, -4, 13]
print("Shifted operator division and its series at infinity verified.")


def eliminate(d, first, bstar, a=F(-1), H=F(2), c=F(1)):
    """Recursion (15) via the constant and 1/X terms of each quotient.

    A pair (v0, v1) represents v0+v1/X. A triple also gives v2/X**2.
    Shifting X by t replaces v2 by v2-t*v1. For the 1/X coefficient
    of a quotient we use exact 1/X**2 numerators while l<first.
    Once l>=first only constants of C_l are needed: at indices <2*first
    there is never a product of two nonzero constant terms.
    """
    m = min(d, 2*first)
    B = [(F(0), H, -H*7)]
    for l in range(1, m+1):
        B.append((F(0) if l < first else bstar if l == first else F(4*l),
                  F(l+1), F(-2*l-3)))
    C = []
    for l in range(m+1):
        v0, v1, v2 = (a if l == d else F(0)), F(0), (c if not l else F(l))
        for j, (a0, a1) in enumerate(C):
            b0, b1, b2 = B[l-j]
            v0 -= a0*b0
            v1 -= a0*b1+a1*b0
            if l < first:
                assert a0 == b0 == 0
                v2 -= a1*b1
        if l == m:
            return v0
        assert v0 == 0
        C.append((v1/H, v2/H if l < first else F(0)))


count = 0
for d in range(1, 19):
    for first in range(1, d+2):
        for bstar in map(F, (-3, -2, 1, 2)):
            expected = (-1 if d <= 2*first else 0)
            if d >= 2*first:
                expected += bstar**2/4
            actual = eliminate(d, first, bstar)
            assert actual == expected
            assert (actual == 0) == (d == 2*first and abs(bstar) == 2)
            count += 1
print(count, "second eliminations verified, including both exceptional signs.")
