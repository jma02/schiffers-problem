"""Exact checks of the two half-integer expansions and order obstruction."""
from math import factorial, prod
from fractions import Fraction as F
from collections import defaultdict

def positive_part(l):
    # Coefficients of e^(2u), omitting gamma(l+3/2)/(2 sqrt(pi)).
    m = max(l,-l-1)
    return {-l-1-h:F((-1)**h*factorial(m+h),
                      factorial(h)*factorial(m-h)*4**h) for h in range(m+1)}

for l in range(-26,27):
    mu = F(2*l+1,2)
    # Divide by the prefactor for mu-1. Use the gamma recursion.
    rhs = defaultdict(F)
    for j,b in positive_part(l).items():
        rhs[j] += mu*b
    for j,b in positive_part(l+1).items():
        rhs[j+2] += b
    assert positive_part(l-1) == {j:b for j,b in rhs.items() if b}
assert positive_part(-1) == {0:1}
assert positive_part(0) == {-1:1}

def series(n,regular):
    if regular:
        offset, mu = n+1, F(2*n+1,2)
        a = F(1,prod(range(1,2*n+2,2)))
    else:
        offset, mu = -n, F(-2*n-1,2)
        a = F(-prod(range(1,2*n,2)))
    for j in range(40):
        yield offset+2*j, a
        a *= F(-1,4*(j+1)*(mu+1+j))

# Real and imaginary coefficients of exp(-ix)*(f_n+i g_n).
r,i = [F(0)], [F(-1)]
for n in range(1,26):
    for regular in (False,True):
        prev = dict(series(n-1,regular))
        lower = {j-1:(j+n)*c for j,c in series(n,regular) if (j+n)*c}
        for j,c in sorted(prev.items())[:-1]:
            assert lower[j] == c
    r,i = (i+[0]), ([-x for x in r]+[0])
    # Undo multiplication by -i for the differentiated polynomial terms.
    for j in reversed(range(n)):
        r[j+1] -= (n+j)*i[j]
        i[j+1] += (n+j)*r[j]
    poly = [sum((r[j]*r[k]+i[j]*i[k]) for j in range(n+1)
                for k in range(n+1) if j+k==l) for l in range(2*n+1)]
    assert poly[0] == 1 and not any(poly[1::2])
    for j in range(n):
        assert poly[2*j+2] == poly[2*j]*F((2*j+1)*(n*(n+1)-j*(j+1)),2*(j+1)) > 0
print("Half-order leading factors, raising, lowering and positive coefficients passed.")
