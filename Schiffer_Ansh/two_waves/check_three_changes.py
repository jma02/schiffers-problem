"""Check the complex slope elimination in the three-change proof.

Conjugated constants are independent symbols. The two copies of the
slope Z and curvature Y are the same in both equations.
"""
import sympy as sp

I = sp.I
Z, Y, ell, N = sp.symbols("Z Y ell N")
b, bc, g, gc = sp.symbols("b bc g gc")
h = b*Z + I*ell*g
hm = bc*Z - I*ell*gc
q = ell**2*N - h*hm
first = -I*ell**3*N - h*(bc*Y - ell**2*gc)
second = I*ell**3*N - (b*Y - ell**2*g)*hm

assert sp.expand(first + I*ell*q + h*bc*(Y + I*ell*Z)) == 0
assert sp.expand(second - I*ell*q + b*hm*(Y - I*ell*Z)) == 0

p = first*second.diff(Y) - second*first.diff(Y)
assert sp.expand(p.diff(Y)) == 0
det = sp.factor(sp.resultant(q, p, Z))
assert sp.expand(det + 4*N**2*(b*bc)**3*ell**8*(g*gc-N)) == 0
print("Resultant", det)
