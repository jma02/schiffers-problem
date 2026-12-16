"""Certify the order 2 and 20 annulus at k=1 and its third-circle test.
Requires python-flint. No numerical discretization of an obstacle is used.
"""

from flint import arb, acb, ctx
ctx.prec = 224

def H(m,r):
    return acb(r.bessel_j(m),r.bessel_y(m))
def gap(m,u,v):
    return (H(m,u).conjugate()*H(m,v)).imag
def dH(m,r):
    return (m/r)*H(m,r)-H(m+1,r)
def jac(u,v):
    return [[(dH(m,u).conjugate()*H(m,v)).imag,
             (H(m,u).conjugate()*dH(m,v)).imag] for m in (2,20)]
def inv(M):
    (p,q),(r,s)=M
    D=p*s-q*r
    assert abs(D)>0
    return [[s/D,-q/D],[-r/D,p/D]]
def dot(p,v):
    return sum(x*y for x,y in zip(p,v))

x=arb("19.8776628718663650615112193405187958")
y=arb("26.1835397682602346731840322519190099")
rad=arb("1e-23")
a=x+arb("0 +/- 1e-23")
b=y+arb("0 +/- 1e-23")
# Contraction on the closed box, with the infinity norm.
B=inv(jac(x,y))
J=jac(a,b)
for i,p in enumerate(B):
    assert abs(dot(p,[gap(m,x,y) for m in (2,20)])) < rad/2
    assert sum(abs(int(i==j)-dot(p,col)) for j,col in enumerate(zip(*J))) < arb("0.1")
# Orders >= b are excluded by the positive radial energy.
assert b<27
for m in range(27):
    if m not in (2,20):
        assert abs(gap(m,a,b))>0,m
c=b*b/a
for m in (2,20):
    assert abs(gap(m,a,c))>0
print("Only orders 2 and 20 at",a,b)
print("Both radial factors nonzero at",c)
# The full shell b < r < b+3 has first Dirichlet eigenvalue > 1.
assert (arb.pi()/3)**2-1/(4*b*b)>1
print("Width three passes the shell test.")
