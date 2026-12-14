"""Algebra checks for simultaneous-edges-by-short-detours.md.

Independent of the analytical transport, path-selection and continuation
arguments. No numerical sampling is used for the theorem's hypotheses.
"""
from fractions import Fraction as F
from itertools import product


def square(z):
    return sum(x*x for x in z)


def diff(x, y):
    return tuple(a-b for a,b in zip(x,y))


def cost_checks():
    # dy = [[a,-b],[b,a]]. Include dy=0.
    count = 0
    for a,b,c,d,x,y in product(range(-2,3), repeat=6):
        g2 = 1+a*a+b*b
        b0 = (F(a*c+b*d,g2), F(-b*c+a*d,g2))
        q = (x,y)
        v = (c,d)
        left = square(diff((a*x-b*y,b*x+a*y),v))+square(q)
        right = g2*square(diff(q,b0))+F(square(v),g2)
        assert left == right
        assert g2*square(b0) <= square(v)
        count += 1
    print(count, "metric decompositions passed")


def scale_checks():
    # If epsilon >= L^-2 then eta/(delta*epsilon) <= L^2 e^(-L/8).
    # Bound it by 3!*8^3/L using just one term of the exponential.
    for l in (100, 1000, 10000):
        exp_lower = F(l,8)**3/6
        assert l*l/exp_lower == F(6*8**3,l)
        assert 2*F(1,4) < 1 and 2*F(1,8) < 1  # area exponents
    for k in (10, 100, 1000):
        c = 4*k**4
        assert c//2 > k**4  # bad upper proportion below 1/8
    # Costs base, normalized y, and w must fit in the larger budget.
    for m,v,c0 in product(range(1,7), range(1,8), (2, 100, 1000)):
        r0 = m*(v+1)+v+5
        k0 = 4+c0*r0
        assert 1+c0*r0 < k0
        assert r0-2-(m*(v+1)+F(1,4)) == v+2+F(3,4)
    print("Length, area, and scale inequalities passed")


def example():
    # n_j = 2^(2^j). In log base two the successive increments
    # are 2^(j-1). The difference coefficient gives the Dini cost.
    for j in range(2,80):
        coeff = F(1,j*2**j)
        assert 2*coeff*(2**j-2**(j-1)) == F(1,j)
        assert sum(F(1,h*2**h) for h in range(j,j+40)) <= 2*coeff
    # Dominating inner term at the selected radius, in the exponent.
    for j in range(3,10):
        rj = 2**(2**(j-1))  # sqrt(n_j)
        rnext = rj*rj
        assert rj-F(rj*rj,2*rj) == F(rj,2)
        assert rnext-F(rnext*rnext,2*rj) <= -F(rnext*rnext,4*rj)
    print("Fourier coefficient and inner radius checks passed")


if __name__ == "__main__":
    cost_checks()
    scale_checks()
    example()
