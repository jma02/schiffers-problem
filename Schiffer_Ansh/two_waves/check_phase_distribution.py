"""Local identities and a three-dimensional example for the phase distribution.
Run with Python and SymPy. These modes test flux through a sphere.
Their traces are not the traces of two incident plane waves.
"""
from sympy import (I, conjugate, diff, exp, im, integrate, pi, re, simplify,
                   sin, symbols)

r, k, s = symbols("r k s", positive=True, real=True)
x, y, u, v, polar, az = symbols("x y u v polar az", real=True)

# After conjugation by exp(ikr)*r**(-s), with n=2*s+1.
def radial(f):
    return diff(f, r, 2)+2*s/r*diff(f, r)+k**2*f

p = exp(I*k*r)*r**(-s)
for h in (1, 1/r):
    assert simplify(radial(p*h)/p - (diff(h,r,2)+2*I*k*diff(h,r)
                                     +s*(1-s)*h/r**2)) == 0
F = x+I*y
lapF = u+I*v
G = (lapF+s*(1-s)*F)/(2*I*k)
assert simplify(2*re(conjugate(F)*G)-im(conjugate(F)*lapF)/k) == 0
assert simplify((x+y)*(y-x)/2-(y**2-x**2)/2) == 0
print("Radial reduction, first intensity correction and orthogonality passed")

# Opposite azimuthal orders in three dimensions. Each mode has two zeros
# on each sphere and the quotient winds twice along each horizontal circle.
H = exp(I*k*r)*(1+I/(k*r))/r
assert simplify(radial(H).subs(s,1)-2*H/r**2) == 0
assert simplify(r**2*im((conjugate(H)*diff(H,r)).expand())
                .simplify()-k) == 0
for sign in (-1, 1):
    Y = sin(polar)*exp(I*sign*az)
    lap = (diff(sin(polar)*diff(Y,polar),polar)/sin(polar)
           +diff(Y,az,2)/sin(polar)**2)
    assert simplify(lap+2*Y) == 0
    assert simplify(Y*conjugate(Y)-sin(polar)**2) == 0
R = exp(2*I*az)
energy = simplify(sin(polar)**2*diff(R,az)*conjugate(diff(R,az))
                  /sin(polar)**2)
assert energy == 4
assert integrate(energy*sin(polar), (polar,0,pi)) == 8
assert 3*integrate(sin(polar)**3,(polar,0,pi)) == 4
for m in range(-7,8):
    assert integrate(R**m,(az,0,2*pi)) == (2*pi if m==0 else 0)
print("Dipoles with common zeros passed through harmonic 7 in both signs")
