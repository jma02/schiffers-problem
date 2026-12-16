"""Finite algebra and sign checks for the argument on exceptional incidence."""
from cmath import exp
from math import cos, sin

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def solve(A, b):
    (a,c),(d,f) = A
    det = a*f-c*d
    assert abs(det)>1e-7
    return ((b[0]*f-c*b[1])/det, (a*b[1]-b[0]*d)/det)

def check(u,v):
    assert abs(u-v)<2e-10*(1+abs(u)+abs(v)),(u,v)

def C(mu,a,c):
    return tuple(-m*a-(m*c).conjugate() for m in mu)

def T(mu,h,x):
    return complex(*solve([(m.real,-m.imag) for m in mu],
                          [-(g*x).real for g in h]))

def N(mu,h,x):
    y=T(mu,h,x)
    return tuple(2*(g*x+m*y).imag for g,m in zip(h,mu))

for j in range(1,41):
    mu=(exp(0.2j*j), (0.5+1.7j)*exp(0.2j*j))
    a=0.2*j+0.3j
    c=(1.2+0.4j)*exp(0.6j*j)
    h=C(mu,a,c)
    x=complex(cos(j),sin(j))
    check(T(mu,h,x),a*x+c*x.conjugate())
    q=1.3*exp(0.43j*j)
    mu1=tuple(q*m for m in mu)
    h1=tuple(g+(4+0.2j)*m for g,m in zip(h,mu))
    for u,v,m in zip(N(mu,h,x),N(mu1,h1,x),mu):
        check(u,v)
        check(u,4*(m*c*x.conjugate()).imag)

    # Reconstruct the row in (10) for an arbitrary direction.
    e=exp(0.7j*j)
    row=solve([N(mu,h,1),N(mu,h,1j)],[-e.imag,e.real])
    check(dot(row,N(mu,h,x)),(e.conjugate()*x).imag)
    # On a zero arc the derivative of W on the tangent must be T.
    wp=T(mu,h,x)/x
    for m,g,expected in zip(mu,h,N(mu,h,x)):
        check(((g+m*wp)*x).real,0.)
        check(2*((g+m*wp)*x).imag,expected)
    # b=N(tau) in the model. The rotated upward directions must be free.
    b=N(mu,h,x)
    tau=complex(*solve(list(zip(N(mu,h,1),N(mu,h,1j))),b))
    check(tau,x)
    down=-1j*tau
    ell=solve([N(mu,h,1),N(mu,h,1j)],[-down.imag,down.real])
    check(dot(ell,b),1.)
    for ang in (-0.72,0.,0.72):
        up=-down*exp(1j*ang)
        assert (up.conjugate()*tau).imag<0.
print("contact derivatives, change of lift, boundary flux and cone signs checked")

# Scalar physical sign in the model fluid y>0. At t>0 the first hit is y=t.
# u_t=-sin(y-t) and u_0=-sin(y), so b=1 at the boundary.
# eta(y)=(1-y/r)^2 up to r. The boundary flux at y=0 is +1.
r=0.36
for t in (0.08,0.03,0.005):
    for j in range(51):
        y=r*j/50
        assert -sin(y-t)+sin(y)>0.9*t
n=10000
out=0.
for j in range(n):
    y=r*(j+0.5)/n
    out+=r/n*(2*(1-y/r)*cos(y)/r+sin(y)*(1-y/r)**2)
assert abs(out-1.)<1e-8
print("positive incoming-angle variation gives positive outward flux")
