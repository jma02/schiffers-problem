"""Exact checks for small-scattering-of-a-combination-determines-the-obstacle.md.
Run with SymPy and assertions enabled. The compactness steps are analytic.
"""
from fractions import Fraction as Q
import sympy as s
if not __debug__:
    raise RuntimeError("Enable assertions")

a,t,y=s.symbols("a t y",real=True)
A,B=s.symbols("A B")
tau,r,b,L=s.symbols("tau r b L",positive=True)
p1=s.exp(s.I*(a-tau*t))
p2=s.exp(s.I*(a+tau*t))
P=s.exp(s.I*a)*(A*s.cos(tau*t)+B*s.sin(tau*t)/tau)
assert s.simplify(A*(p1+p2)/2+B*(p2-p1)/(2*s.I*tau)-P.rewrite(s.exp))==0
assert s.simplify(s.limit(P,tau,0)-s.exp(s.I*a)*(A+B*t))==0
print("Incident combination and confluent limit passed")

# Koebe on the disk of radius y/2, step beta*y.
beta=Q(1,1024)
d=2*beta
assert (1-d)/(1+d)**3>Q(1,2)
assert (1+d)/(1-d)**3<Q(3,2)
assert 2*beta*128+Q(3,2)<2
assert Q(4,128)<Q(1,8)
print("Physical disk inclusion and step constants passed")

# At z=i*y the ratio (b+z)/(b-z) has argument 2*atan(y/b).
# On |z|=b its real part vanishes. For Im z>0 its imaginary part is positive.
x=s.symbols("x",real=True)
w=(b+x+s.I*y)/(b-x-s.I*y)
assert s.simplify(s.re(w)-(b*b-x*x-y*y)/((b-x)**2+y*y))==0
assert s.simplify(s.im(w)-2*b*y/((b-x)**2+y*y))==0
assert s.simplify(s.diff(2*s.atan(y/b),y)-s.im(s.diff(w,y)/w).subs(x,0))==0
assert s.solve(s.Eq(2*(s.Symbol("H")+s.Rational(1,8)),1),s.Symbol("H"))==[s.Rational(3,8)]
print("Harmonic measure and the comparison threshold passed")

rho=s.symbols("rho",positive=True)
ramp=s.log(r/rho**2)/(-s.log(rho))
energy=s.integrate(2*s.pi*r*s.diff(ramp,r)**2,(r,rho**2,rho))
assert s.simplify(energy+2*s.pi/s.log(rho))==0
assert s.limit(energy,rho,0,dir="+")==0
print("Point cutoff energy passed")
