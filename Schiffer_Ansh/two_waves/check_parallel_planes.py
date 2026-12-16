"""Exact checks for uniqueness-near-parallel-planes.md. Run with sympy."""
import sympy as sp
if not __debug__:
    raise RuntimeError("Use assertions")

t,s,y=sp.symbols("t s y",real=True)
tau=sp.symbols("tau",real=True,positive=True)
a,b,u,v,alpha=sp.symbols("a b u v alpha",real=True)
A=a+sp.I*b
B=u+sp.I*v
h=A*sp.cos(tau*t)+B*sp.sin(tau*t)/tau
assert sp.simplify(sp.diff(h,t,2)+tau**2*h)==0
assert sp.simplify(sp.limit(h,tau,0)-A-B*t)==0
def square(z):
    return sp.expand(z*sp.conjugate(z))

assert sp.trigsimp(square(sp.diff(h,t))+tau**2*square(h)
                   -square(B)-tau**2*square(A))==0
print("Scalar equation, coalescing directions and derivative identity passed")

p=sp.sin(tau*(t-s))/tau
a0=-sp.sin(tau*s)/tau
b0=sp.cos(tau*s)
assert sp.trigsimp(a0*sp.cos(tau*t)+b0*sp.sin(tau*t)/tau-p)==0
combo=(sp.exp(-sp.I*tau*s)*sp.exp(sp.I*tau*t)
       -sp.exp(sp.I*tau*s)*sp.exp(-sp.I*tau*t))/(2*sp.I*tau)
assert sp.simplify(combo-p.rewrite(sp.exp))==0
assert sp.trigsimp(tau**2*a0**2+b0**2-1)==0
assert sp.simplify(sp.limit(p,tau,0)-t+s)==0
print("Two incident phases and the normalization in Section 5 passed")

f=sp.Function("f")(t,y)
phase=sp.exp(sp.I*alpha*y)
def transverse(g):
    return sp.diff(g,y)-sp.I*alpha*g

assert sp.simplify(transverse(phase*h))==0
assert sp.simplify(phase*sp.diff(f/phase,y)-transverse(f))==0
print("Transverse derivative and Dirichlet conjugation passed")
