"""Formal series checks for the curvature condition. Requires sympy."""
import sympy as sy
x,b,c,d,e,r,s,p,g,t,a,Y=sy.symbols('x b c d e r s p g t a Y', nonzero=True)
def trunc(expr):
    return sy.series(expr,x,0,3).removeO().expand()
# x=1/S; sine argument equals an integer multiple k*sqrt(b) of pi plus delta.
k=sy.Symbol('k',nonzero=True)
z=k*sy.sqrt(b+d*x**2+e*x**4)
delta=sy.series(z-k*sy.sqrt(b),x,0,6).removeO()
test=sy.series((delta-delta**3/6)/z + r*x**2*(1-delta**2/2)
               +s*x**4*(1-delta**2/2+z*delta),x,0,6).removeO()
rr=-d/(2*b)
ss=3*d**2/(8*b**2)-e/(2*b)
assert sy.simplify(test.subs({r:rr,s:ss}))==0
# Exact three factors from sinh(z)/z, cosh(z), cosh(z)-z*sinh(z).
u2=g/x*sy.sqrt(1-4*p*c*x**2/g**2)
factor=trunc(g/(u2*x)+r*g*x+s*g*x**3*(1-u2))
Dlog=trunc(u2-g/x)+trunc(sy.log(factor))
assert sy.simplify(Dlog-(g*r-2*p*c/g)*x-(2*p*c/g**2-g**2*(s+r**2/2))*x**2)==0
# Kernel on a backward displacement t.
diff=c*x**2-c*x**2/(1-t*x)**2
prime=-2*c*x**3/(1-t*x)**3
def kernel(opposite):
    return trunc(prime*(-p*opposite+p**2*opposite**2*diff/2))
def moment(kernel):
    poly=sy.Poly(kernel,t)
    return sum(val*sy.factorial(n)/g**(n+1) for (n,),val in poly.terms())
m=trunc(sy.log(1+moment(kernel(x**-2))))
assert sy.simplify(m-2*p*c*x/g-6*p*c*x**2/g**2)==0
end=moment(kernel(a/x).subs(c,Y))
assert sy.simplify(end-2*p*a*Y*x**2/g)==0
even=(Dlog-m).coeff(x,2).subs({r:rr,s:ss})
assert sy.simplify(even+4*p*c/g**2-g**2*(e*b-d**2)/(2*b**2))==0
print("Sine constraints, two leading terms, both kernels and even coefficient passed.")
