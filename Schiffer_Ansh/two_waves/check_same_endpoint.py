"""Checks for same-endpoint-on-different-sheets.md.

Use python-flint for the bounds. Standard complex arithmetic supplies
independent numerical checks on the spirals and a model contour.
"""
from flint import arb, acb, ctx
import math
import cmath

ctx.prec = 160
rho = arb(1)/4000
gamma = acb(-arb(4).log(), 2*arb.pi())/3000
eps = arb("1e-6")
r, R = arb("0.49"), arb("1.01")
v = abs(gamma)*R
logsize = rho/(r-rho)
variation = rho/(r*(r-rho))
assert 2*v*v.exp()+eps*2*(logsize+variation)<arb(".01")
assert R*v*v.exp()+eps*2*logsize<arb(".01")
assert (1+R/1000)*(1+R/4000)<2
assert (1+R/4000)/1000+(1+R/1000)/4000<2
assert gamma.real.exp()>arb(".99")
assert eps*3*rho/(1-rho)<arb("1e-8")
for t in (1000,4000):
    assert t*(t*gamma.real).exp()>600
assert 600*(1-arb(1)/99)*(-4000*abs(gamma)/99).exp()>500
assert (1+arb(4100)/1000)*(1+arb(4100)/4000)*rho/(980-rho)<1
assert ((3000*gamma).exp()-arb(1)/4).contains(0)

a = float(rho)
g = complex(gamma)
P = lambda z: (1-z/1000)*(1-z/4000)
F = lambda z: z*cmath.exp(g*z)+1e-6*P(z)*cmath.log(1-a/z)
Q = F(1000)
assert abs(F(4000)-Q)<1e-10
points = [F(1000+j) for j in range(3001)]
turn = sum(cmath.phase(y/x) for x,y in zip(points,points[1:]))/(2*math.pi)
assert abs(turn-1)<1e-12
for sign in (-1,1):
    u = 10**5
    z = a+a/100*cmath.exp(complex(-u,sign*u*u))
    # Analytic continuation, using the unwrapped logarithm even when
    # the small displacement underflows at this value of u.
    L = math.log(a/100)-u+sign*1j*u*u-cmath.log(z)
    Y = z*cmath.exp(g.conjugate()*z)+1e-6*P(z)*L
    assert abs(Y/(1e-6*P(a)*u*u)-sign*1j)<2e-5

# Closed path x=1-exp(i theta) based at zero, enclosing 1.
# f=log(1-x) has increment 2*pi*i. Integration by parts gives
# lambda I(lambda)=2*pi*i*(exp(-lambda)-1).
tau = 2j*math.pi
N = 32768
for lam in (1.3+.4j,-1.1+.2j):
    total = 0j
    for j in range(N):
        t = tau*(j+.5)/N
        total -= cmath.exp(-lam*(1-cmath.exp(t)))*t*cmath.exp(t)*tau/N
    assert abs(lam*total-tau*(cmath.exp(-lam)-1))<2e-7
# Exterior C'(z)=tau*(1/z+1/(1-z)). A circuit of 0 detects both ends.
jump = 0j
for j in range(120):
    z = -.2*cmath.exp(tau*j/120)
    jump += tau*(1/z+1/(1-z))*z*tau/120
assert abs(jump-tau*tau)<1e-11
print("Bounds on the two curves, lifted spirals and winding one passed.")
print("Contour identity and endpoint jump passed.")
