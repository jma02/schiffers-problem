"""Directed interval tests of the screened boundary Born series and capacity data bound.

Run with python-flint. All finite-order Born approximations below use the
same incident wave. The example has k=1, true soft sphere radius .3.
"""
from flint import acb, arb, ctx
from math import factorial

ctx.prec = 256


def sphere(x,n):
    j=[x.sin()/x,x.sin()/x**2-x.cos()/x]
    y=[-x.cos()/x,-x.cos()/x**2-x.sin()/x]
    for l in range(1,n):
        j.append((2*l+1)*j[-1]/x-j[-2])
        y.append((2*l+1)*y[-1]/x-y[-2])
    return j,y


def screened(x,n):
    small=[x.sinh()/x,(x*x.cosh()-x.sinh())/x**2]
    large=[(-x).exp()/x,(1+1/x)*(-x).exp()/x]
    for l in range(1,n):
        small.append(small[-2]-(2*l+1)*small[-1]/x)
        large.append(large[-2]+(2*l+1)*large[-1]/x)
    return small,large


def forward_test():
    a,m=arb(".3"),arb(".832")
    n=14
    j,y=sphere(a,n)
    i,q=screened(m*a,n)
    raw=[]
    tau=[]
    for l in range(n+1):
        assert i[l]>0 and q[l]>0
        h=acb(j[l],y[l])
        raw.append(acb(0,2*l+1)*j[l]/h)
        tau.append(acb(0,1)*j[l]*h/(m*i[l]*q[l])-1)
    rho=(1+1/m**2)*((m*a).exp()-1)
    # For x<=1, |j_l(x)|<= x^l/(2l+1)!! and |y_l(x)|>=l!/(2 x^(l+1)).
    # The latter follows from -y_0>=1/(2x), -y_1/-y_0>1/x, and recurrence.
    # In this orthogonal spherical basis each relative-trace eigenvalue <=rho.
    tail=2*a**(2*n+3)/(factorial(n+1)**2)/(1-a*a/(n+2)**2)
    print("k=1, a=.3, upper norm bound for reference iteration",rho)
    for p in (0,1,2,4,8,16,24):
        # Difference between actual and pth series for entire forward column,
        # including angular tail. At forward direction P_l(1)=1.
        error=abs(sum(value*(-t)**(p+1) for value,t in zip(raw,tau)))
        trunc=tail*rho**(p+1)
        universal=a*(1+1/m**2)*(m*a).exp()*rho**(p+1)/(1-rho)
        print("order",p,"physical forward error",error,"+/-",trunc,
              "shape-independent upper bound",universal)
        assert error+trunc<universal
    assert error+trunc<arb("1e-8")


def capacity_test():
    # Independent unit-ball datum with absolute tail as above at x=1.
    n=15
    j,y=sphere(arb(1),n)
    tail=arb(2)/(factorial(n+1)**2)/(1-arb(1)/(n+2)**2)
    F=sum(acb(0,2*l+1)*j[l]/acb(j[l],y[l]) for l in range(n+1))
    F+=acb(arb(0,tail),arb(0,tail))
    r=F.real/F.imag
    t0,t1=arb(".12755452"),arb(".12755455")
    assert t0.bessel_y(0)/t0.bessel_j(0)<r<t1.bessel_y(0)/t1.bessel_j(0)
    ball=(-1/r).atan()
    print("length-independent cylindrical radius interval",t0,t1,"ball bound",ball)
    m=arb(".832")
    threshold=((1+1/(1+1/m**2)).log())/m
    print("screened convergence sufficient limit",threshold)
    # To exclude every smaller capacity at once, use monotonicity in a.
    def score(a):
        rho=(1+1/m**2)*((m*a).exp()-1)
        return abs(F)**2*(1-rho)+a*(a*(1+m*m).sqrt()).exp()*F.real
    lo,hi=arb(0),threshold
    for _ in range(42):
        mid=(lo+hi)/2
        if score(mid)>0:
            lo=mid
        else:
            hi=mid
    assert score(lo)>0
    print("unit far-field F(d)",F,"all realizing capacities obey k*a >",lo)
    for f in (arb("1.2"),arb(4),arb(8)):
        print("focal length f and lower minor semiaxis from capacity",
              f,f/(f/lo).sinh())


if __name__=="__main__":
    forward_test()
    capacity_test()
