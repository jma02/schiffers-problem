"""Check the signed logarithms and examples for two reflected ends."""
import sympy as s
from math import sqrt
A,a,b,P,Q,E,F,L,t=s.symbols('A a b P Q E F L t', nonzero=True)
D=2*(a-b)
U=P-Q+2*b*L+2*(a-b)/A
# Inverse-power coordinate t=1/T, 1/S through t^3.
z=t-L*t**2+(L**2-D)*t**3
def corr(x,v,p,e):
    return 2*A*v*x+(A*p+2*v)*x**2+(A*e+2*p+v*(6+A**2*v)/A)*x**3
g=s.expand((corr(t,a,P,E)-corr(z,b,Q,F))/A)
assert s.simplify(g.coeff(t,1)-D)==0
assert s.simplify(g.coeff(t,2)-U)==0
assert s.simplify(U-U.subs(A,-A)-4*(a-b)/A)==0
h=g.coeff(t,3).subs(b,a)
assert s.simplify(h-h.subs(A,-A)-4*(P-Q+2*a*L)/A)==0

for pole in (3-sqrt(8),6+1/(1/3-6)):
    delta=min(abs(pole-c) for c in (0,6,12))
    eps=(1-delta)**2/4
    assert 0<delta<1 and eps/(1-delta)**2<1
    vals=[1+1j*eps/(c-pole)**2 for c in (0,6,12)]
    assert min(z.imag for z in vals)>0
    for z in vals:
        for d in (1j,0.6+0.8j,1):
            assert abs(d.conjugate()*d*z-z)<1.e-10
for n in range(40,400):
    assert 19*(2*n-12*n//5)+2*n < 0
assert 3*5/4 < 5 and 3/4 < 1 < 5/4
print("Signed reflected coefficients, both examples, rotation and cutoff margins passed.")
