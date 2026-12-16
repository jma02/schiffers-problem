"""Checks for one-wave-near-any-segment.md. Needs sympy and mpmath.

The final tests use directly evaluated series and complex Bessel functions.
They check the expansions on model coefficients, not the PDE on an obstacle.
"""
import sympy as s
from mpmath import mp
if not __debug__:
    raise RuntimeError("Use assertions")

# Odd reflection and interchange. T(s,t)-T(t,s)=P(z,w)-P(w,z)=p.
U,V,p=s.symbols("U V p")     # U=T(s,t), V=T(s,-t)
T_minus_s_t=-(V-p)
T_minus_s_minus_t=-(U-p)
assert s.expand(T_minus_s_t-T_minus_s_minus_t-(U-V))==0
a,b,M=s.symbols("a b M")
period=2*s.pi*s.I
def D(a,b):
    return U+(a+b)*M-V-(a-b)*M
assert s.expand(D(a+period,b)-D(a,b))==0
assert s.expand(D(a,b-period)-D(a,b)+2*period*M)==0
assert s.expand((a+period+b+period)*M-(a+b)*M-2*period*M)==0
print("Even difference and logarithm changes passed")

# Successive coefficient in the mixed equation and its order derivative.
j,nu=s.symbols("j nu")
ratio=-1/(4*(j+1)*(j+1+nu))
assert s.simplify((j+1)*(j+1+nu)*ratio+s.Rational(1,4))==0
assert s.simplify(s.diff((j+1)*(j+1+nu)*ratio,nu))==0
print("Mixed series recurrences passed")

mp.dps=54
ii=mp.j
def lifted(n,z,lw):
    # Direct value and order derivative of (5), including the finite
    # part due to the simple zeros of the reciprocal gamma function.
    w=mp.exp(lw)
    b=db=mp.mpc(0)
    for k in range(90):
        m=k+n
        t=(-z/2)**k*(w/2)**m/mp.factorial(k)
        if m<0:
            db+=t*(-1)**(-1-m)*mp.factorial(-1-m)
        else:
            b+=t/mp.factorial(m)
            db+=t*(lw-mp.log(2)-mp.digamma(1+m))/mp.factorial(m)
    return b,db

for arg in ["-0.3","0.05","0.4"]:
    lam=mp.mpc("1.2",arg)
    xi=mp.mpc("1.4","0.35")
    r,q=mp.exp(lam),mp.exp(xi)
    for n in [-7,-3,-1,0,1,2,6]:
        z=r*q
        b,db=lifted(n,z,lam-xi)
        b2,db2=lifted(n,z,lam-xi+2*mp.pi*ii)
        f=lambda order: mp.exp(-order*xi)*mp.besselj(order,r)
        assert abs(b-f(n))<mp.mpf("1e-40")
        assert abs(db-mp.diff(f,n))<mp.mpf("1e-40")
        assert abs(b2-b)+abs(db2-db-2*mp.pi*ii*b)<mp.mpf("1e-40")
print("Direct series, negative orders and one full turn passed")

# Check (8)-(10) and the nonzero change of both leading coefficients
# on a finite model, using actual order differentiation in the sum.
def pair(n,xi,eps):
    b=mp.exp(-n*xi-eps*ii*mp.pi*(n/2+mp.mpf("0.25")))/mp.sqrt(2*mp.pi)
    return b,(-xi-eps*ii*mp.pi/2)*b

m={-2:mp.mpc("0.4","0.7"),0:mp.mpc("1","0.9"),1:mp.mpc("0.6","0.3")}
e={-2:2,0:ii,1:-3}
xi=mp.mpc("1.2","0.24")
def leading(xi,eps):
    return sum(e[n]*pair(n,xi,eps)[0]-2*m[n]*pair(n,xi,eps)[1] for n in m)
for eps in (-1,1):
    jump=leading(xi+2*mp.pi*ii,eps)-leading(xi,eps)
    expected=4*mp.pi*ii*sum(m[n]*pair(n,xi,eps)[0] for n in m)
    assert abs(jump-expected)<mp.mpf("1e-43")
    assert abs(expected)>1

for angle in [0,mp.mpf("0.2"),mp.mpf("-0.31")]:
    errors=[]
    for R in [200,2000,20000]:
        r=R*mp.exp(ii*angle)
        f=lambda order: mp.exp(-order*xi)*mp.besselj(order,r)
        actual=sum(e[n]*f(n)-2*m[n]*mp.diff(f,n) for n in m)
        approx=sum(mp.exp(sign*ii*r)*leading(xi,sign) for sign in (-1,1))
        errors.append(abs(mp.sqrt(r)*actual-approx)*mp.exp(-abs(r.imag)))
        assert abs(mp.diff(lambda a: mp.besselj(a,r),1)
                   -mp.pi*mp.bessely(1,r)/2-mp.besselj(0,r)/r)*mp.exp(-abs(r.imag))<mp.mpf("1e-40")
    assert errors[-1]<errors[0]/20
    print("angle",mp.nstr(angle,3),"scaled errors",*[mp.nstr(x,4) for x in errors])

# Positive real part of H above the angular cutoff, including both rays.
for sig in (-1,1):
    for side in (-1,1):
        for scale in ["0.5","1","10","1000"]:
            power=sig*mp.mpf(scale)*mp.exp(side*ii*mp.pi/8)
            den=1+power**2
            assert (1/den).real>0 and abs(mp.arg(1/den))<=mp.pi/4
print("Shrinking-sector estimate passed")
