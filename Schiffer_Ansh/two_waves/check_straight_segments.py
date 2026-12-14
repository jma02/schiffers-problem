"""Exact checks for straight-segments-and-nonanalytic-walls.md.

The analytic proof uses a surface with two plane coordinates. Test the
integral formula on plane exponentials, and the sign and scale of the
reflected equation on oblique lines. Only standard-library arithmetic.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import factorial as fac


def beta_integral(i, j):
    # Integrate t^i (1-t)^j from 0 to 1.
    return F(fac(i)*fac(j), fac(i+j+1))


def check_integral(N):
    # Apply (3) to exp(alpha*x+beta*y), alpha*beta = -p.
    # Translate Q to zero and put X=alpha*A, Y=beta*conj(A).
    # On the segment from Q to P the kernel term of index n is
    # (-X*Y)^n t^n (1-t)^n / (n!)^2. The derivatives in the two
    # parts of the form contribute X and n/t, respectively.
    coeff = defaultdict(F)
    coeff[0, 0] = F(1)
    for n in range(N//2+1):
        for i in range(N+1-2*n):
            for j in range(N+1-2*n-i):
                weight = F((-1)**n, fac(n)**2*fac(i)*fac(j))
                h = i+j+n
                if 2*n+i+j < N:
                    coeff[n+i+1, n+j] += weight*beta_integral(h, n)
                if n:
                    coeff[n+i, n+j] += weight*n*beta_integral(h-1, n)
    for i in range(N+1):
        for j in range(N+1-i):
            # The answer is exp(X) with no dependence on Y.
            assert coeff[i, j] == (F(1, fac(i)) if j == 0 else 0)
    # Mixed derivative of the kernel at each bidegree (n,n).
    for n in range(N):
        assert F((-1)**(n+1)*(n+1)**2, fac(n+1)**2) == -F((-1)**n, fac(n)**2)


def check_reflection(a, b):
    # Reflection across a line of tangent (a,b) through the origin.
    # Translations do not affect these derivative or phase comparisons.
    c, s = F(a*a-b*b, a*a+b*b), F(2*a*b, a*a+b*b)
    assert (c*a+s*b, s*a-c*b) == (a, b)
    assert (-c*b+s*a, -s*b-c*a) == (b, -a)
    # The conjugate plane coordinates are interchanged with factors
    # c+i*s and c-i*s. Their product is one in the mixed equation.
    assert c*c+s*s == 1
    for x, y in [(1, 0), (0, 1), (-7, 24)]:
        X, Y = c*x+s*y, s*x-c*y
        assert X*X+Y*Y == x*x+y*y
        assert X*a+Y*b == x*a+y*b


if __name__ == "__main__":
    check_integral(32)
    print("Formula (3) agrees with the plane exponential through degree 32.")
    for a in range(-10, 11):
        for b in range(-10, 11):
            if a or b:
                check_reflection(a, b)
    print("Reflection and phase checks passed for 440 tangent vectors.")
