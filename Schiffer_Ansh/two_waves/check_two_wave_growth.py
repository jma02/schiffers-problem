"""Exact algebra checks for growth-for-every-combination-of-two-measured-waves.md."""
import sympy as s
if not __debug__:
    raise RuntimeError("Use assertions")
i=s.I
# A plane and its conjugate, including the negative angular orders.
z,w,a,b=s.symbols("z w a b",nonzero=True)
for l in range(-10,11):
    h=abs(l)
    raw=z**l*(a*i**h+b*(-i)**h)/2
    fixed=raw*((-1)**h if l<0 else 1)
    assert s.simplify(fixed-(a*(i*z)**l+b*(-i*z)**l)/2)==0
p=s.symbols("p")
roots=[i*z,-i*z,i*w,-i*w]
poly=s.Poly(s.prod(p-r for r in roots),p)
assert poly.nth(0)==z**2*w**2
for r in roots:
    assert s.simplify(poly.eval(r))==0
    assert s.simplify(poly.eval(r).subs(w,-z))==0
print("Signed angular recurrence, including opposition, passed")

t,y,tau,m,c=s.symbols("t y tau m c",real=True,positive=True)
ar,ai,br,bi=s.symbols("ar ai br bi", real=True)
P=s.exp(i*c*y)*((ar+i*ai)*s.cos(tau*t)+(br+i*bi)*s.sin(tau*t)/tau)
D=[P,s.diff(P,t),s.diff(P,y),s.diff(P,t,y)]
assert [s.re(q.subs({t:0,y:0})) for q in D]==[ar,br,-c*ai,-c*bi]
print("Low-order incident derivatives passed")

X,Y=s.symbols("X Y",real=True)
V=s.Function("V")(X,Y)
g=s.exp(X+i*Y)*(s.diff(V,X)-i*s.diff(V,Y))
assert s.simplify(s.diff(g,X)+i*s.diff(g,Y)
        -s.exp(X+i*Y)*(s.diff(V,X,2)+s.diff(V,Y,2)))==0
d,R=s.symbols("d R",positive=True)
q=s.symbols("q",real=True)
ratio=(R+d-s.sqrt((R-d*q*X)**2+(d*q*Y)**2))/d
assert s.simplify(s.diff(ratio,q).subs(q,0)-X)==0
assert s.simplify(s.diff(ratio,q,2).subs(q,0)+d*Y**2/R)==0
print("Weighted derivative and scaled distance passed")
