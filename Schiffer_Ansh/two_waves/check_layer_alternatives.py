"""Checks for two-waves-through-a-layer-around-an-arbitrary-wall.md.
Uses SymPy. These local calculations do not verify compactness of fields.
"""
from sympy import (I, Rational, diff, exp, expand, Function, integrate,
                   log, pi, simplify, symbols)

# Flat wall, non-normal wave.  Independent complex variables, k=1.
z, w = symbols("z w")
A, B = Rational(3,5), Rational(4,5)
def plane(z,w,l,m):
    return exp((I*l+m)*z/2 + (I*l-m)*w/2)
def double(z,w,l,m):
    u1 = (I*l+m)/2
    u2 = (I*l-m)/2
    assert simplify(4*u1*u2+1)==0
    return ((exp(u1*z)-1)/u1)*((exp(u2*w)-exp(u2*z))/u2)
for l,m in [(A,B), (B,-A), (-A,B)]:
    def H(z,w):
        return plane(z,w,l,m)-plane(z,w,l,-m)
    assert H(z,z).simplify()==0
    assert simplify(diff(H(z,w),z,w)+H(z,w)/4)==0
    diff2 = double(z,w,l,m)-double(z,w,l,-m)
    assert simplify(expand(H(z,w)-H(0,w)+H(0,z)+diff2/4))==0
print("Reflected waves and the sign and endpoints of (7) passed")

# Re(delta |U|^2 / 2) + |U|^2 equals |grad U|^2 when delta U=-U.
x,y = symbols("x y",real=True)
f,g = [Function(a)(x,y) for a in ("f","g")]
squared = f**2+g**2
balance = squared+sum(diff(squared,a,2) for a in (x,y))/2
balance = balance.subs({diff(u,y,2):-u-diff(u,x,2) for u in (f,g)})
assert expand(balance-sum(diff(u,a)**2 for u in (f,g) for a in (x,y)))==0
r, q = symbols("r q",positive=True)
energy = integrate(2*pi*q*diff(log(r/q)/log(1/r),q)**2,(q,r**2,r))
assert simplify(energy-2*pi/log(1/r))==0
print("Local energy identity and two-dimensional capacity test passed")
