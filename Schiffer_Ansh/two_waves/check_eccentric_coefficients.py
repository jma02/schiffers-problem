"""Exact checks for eccentric-circles-for-algebraic-exterior-maps.md.

Uses Python's fractions and SymPy. No floating-point comparisons.
"""
from fractions import Fraction as Q
import sympy as S

r, c, w, z = S.symbols("r c w z")
R2 = (c+r)*(c+1/r)
T = c+R2*w/(1-c*w)
Z = lambda w: (1+r*w)/(w+r)
lam = r*(1+c*r)/(r+c)
assert S.cancel(Z(T)-lam*Z(w)) == 0
assert S.cancel(Z((1-r*z)/(z-r))-z) == 0
assert S.cancel((R2-1-c**2)/c-r-1/r) == 0
print("Reflection and coordinates checked")

# Use x=r^2. Bound the tail of -log(1-x) after m terms
# by x^(m+1)/((m+1)(1-x)).
def threshold(r, m=200):
    x = r*r
    upper = 1/x+x-sum(x**j/j for j in range(1, m+1))
    return upper-x**(m+1)/((m+1)*(1-x)), upper


lo, hi = Q("0.93133305"), Q("0.93133306")
assert threshold(lo)[0] > 0 and threshold(hi)[1] < 0
assert lo+1/lo-2 < Q("0.005063")
print("Threshold strictly between 0.93133305 and 0.93133306")
print("Sufficient coefficient 0.005063 rounds upwards")

assert R2.subs({r: S.Rational(1, 2), c: 1}) == S.Rational(9, 2)
assert lam.subs({r: S.Rational(1, 2), c: 1}) == S.Rational(1, 2)
# Derivative estimate after moving the rational term and squaring.
room = 20-(1-Q(5, 9))**-2
assert room > 0 and Q(9, 4)**2*(1+Q(5, 9))**7 < room**2
assert Q(9, 2)+1 == Q(11, 2)
assert Q(9, 2) > 4+Q("0.005063")
print("Example checked, first nonintegral relative exponent 11/2")
