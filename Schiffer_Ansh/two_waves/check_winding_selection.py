"""Finite checks for winding selection. Uses SymPy and exact rational arithmetic."""
from fractions import Fraction as F
import sympy as s

# Sample loop A(0)=A(1)=B(0)=B(1)=0. Q is the diagonal derivative.
# Match the l-th coefficient of 1/(-w) in (6) directly from the kernel.
t, v = s.symbols("t v")
A = t*(1-t)*(1+2*t)
B = t*(1-t)
Q = 1+t**2
# J_n = (-p)^n * ((X-A)*(-B))^n/(n!)^2; p=1.
# At l+1 in 1/(-w), transform weight (l!)^2/(-1)^l.
# Test individual powers A^j, with n=l+j, on each side.
for l in range(5):
    for j in range(4):
        left = s.integrate(Q*(-B)**l*(-A*B)**j*s.factorial(l) /
                           (s.factorial(j)*s.factorial(l+j)),(t,0,1))
        L = -s.integrate(s.expand(Q*A**j*(B.subs(t,v)-B)**j /
                                  s.factorial(j)**2),(t,0,v))
        right = -s.integrate((-B.subs(t,v))**l*L.diff(v),(v,0,1))
        assert s.simplify(left-right) == 0, (l,j,left,right)

# Signed crossings of a horizontal path r_i -> 0 against independent
# oriented loops. Each rising crossing changes winding by +1 for this path.
def crossing(center, width, r):
    return int(0 < center+width < r)-int(0 < center-width < r)

loops = [(F(0), F(1,9)), (F(1,2), F(1,12)), (F(0), F(3,4))]
r = F(1,2)
for a in range(-5,6):
    for b in range(-5,6):
        for c in range(-5,6):
            counts = (a,b,c)
            n = sum(j*crossing(x,d,r) for j,(x,d) in zip(counts,loops))
            assert n == (a+c)-(b+c)
            assert (n == 0) == (a == b)

# f(z)=z+c/(z-1/2)^m. On the closed exterior the divided difference
# of the perturbation is at most m*c*2^(m+1). Center image differs from f(2).
for m in range(2,45):
    c = F(1,m*2**(m+3))
    assert m*c*2**(m+1) == F(1,4)
    assert c/(-F(1,2))**m != 2+c/(F(3,2))**m
print("Transform coefficients, oriented intersections and examples passed.")
