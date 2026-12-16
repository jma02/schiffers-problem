"""Check algebra in two-nonparallel-waves-near-any-segment.md using SymPy."""
import sympy as sp
if not __debug__:
    raise RuntimeError("Use assertions")
I=sp.I
x,y,d,h,a,b,z,w=sp.symbols("x y d h a b z w",real=True)
alpha=I*(d-I*h)/2
beta=I*(d+I*h)/2
assert sp.simplify(alpha*(x+I*y)+beta*(x-I*y)-I*(d*x+h*y))==0
assert sp.simplify(4*alpha*beta+d*d+h*h)==0
assert sp.re(alpha*(x+I*y))==(h*x-d*y)/2
s,t=sp.symbols("s t")
def Phi(q):
    return a*sp.cosh(q)
assert sp.simplify(Phi(s+2*sp.pi*I)-Phi(s))==0
assert sp.simplify(Phi(-t)-Phi(t))==0
assert sp.simplify((sp.expand_complex(sp.sinh(x+I*y)*sp.sinh(x-I*y))
              -(sp.cosh(2*x)-sp.cos(2*y))/2).rewrite(sp.exp).expand())==0
print("Incident phase, reflected chart and separated coefficient passed")

u,v=sp.symbols("u v",nonzero=True)
fx=a*(u+1/u)/2
fy=a*(v+1/v)/2
L1=1-2*(z+I*w)/(a*u)+u**(-2)
L2=1-2*(z-I*w)/(a*v)+v**(-2)
assert sp.simplify((fx-z-I*w)*(fy-z+I*w)-a**2/4*u*v*L1*L2)==0
G,M=sp.symbols("G M")
for n in (-5,-2,1,3):
    inc=2*sp.pi*I*n
    assert sp.simplify((G+(s+t+inc)*M)-(G+(s+t)*M)-inc*M)==0
print("Kernel logarithm factorization and period removal passed")

J=sum((-z*w/4)**n/sp.factorial(n)**2 for n in range(11))
assert sp.simplify(sp.diff(J,z,w)+J/4-(-z*w/4)**10/(4*sp.factorial(10)**2))==0
assert J.subs(z,0)==1 and sp.diff(J,w).subs(z,0)==0
print("Truncated Riemann kernel and endpoint terms passed")
