"""Exact rational verification of the three-dimensional volume bound.

Run with assertions enabled. No quadrature library or binary floats are used
for the inequalities.
"""
from fractions import Fraction as F
from math import isqrt

a,b = F(45,100), F(229,1000)
v = F(2043,1000)
cut = F(198,100)
t = F(47,100)
C = F(395,1000)
for val in (a,b):
    assert val*(1-val)**2*27*(v-1)**2 < 4
assert F(1,3) + 18*(1-1/(v-1)**2)/27/(F(4,3)-a) < C
pieces=10000
scale=10**12
def upper(j):
    lo, hi = F(3*j,2*pieces)**2, F(3*(j+1),2*pieces)**2
    A = cut + lo*(t*a-1)
    B = t*lo
    if A<=B*b:
        return 0
    x=a
    if B:
        root = hi**2+hi*A/B
        root = F(isqrt((scale**2*root.numerator)//root.denominator),scale)-hi
        x=min(a,max(b,root))
    # use a tangent at x, evaluated at whichever endpoint is larger
    value=hi*x*(A-B*x)/(hi+x)
    slope=hi*(hi*A-B*(2*x*hi+x*x))/(hi+x)**2
    bound=value+max(slope*(a-x),slope*(b-x))
    return -((-bound.numerator*scale)//bound.denominator)
assert cut + F(9,4)*(t*(a-b)-1)<0
I=F(3*sum(upper(j) for j in range(pieces)),2*pieces*scale)
assert I < F(29884,100000)
# Alternating bounds in Machin's formula.
def partial(q,n):
    return sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))

pi_up=F(31416,10000)
assert 16*partial(5,7)-4*partial(239,4) < pi_up
lower=6*(cut-1+t*(a-C))/(pi_up**2*I)
assert lower > F(2046,1000) > v
assert 6*(cut-1+t*(a-C))/(pi_up**2*F(29884,100000)) > F(2046,1000)
print("Upper bound on radial integral:", I)
print("Conditional volume lower bound:", lower)
print("This contradicts the assumed upper bound", v)
