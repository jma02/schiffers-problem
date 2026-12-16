"""Interval checks for the two-wave disk zero bound. Requires python-flint."""
from flint import arb, ctx
from math import isqrt
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec=100
pi=arb.pi()
A=arb(6)/5
B=arb(9)/25

def F(x):
    return A*x+B*x**3

# Integral enclosures. For the bonus use
# sin(F(x))/x = (A+B x^2) * sinc(F(x)), with sinc(t)=sin(t)/t.
# For 0<=x<=1/N use the bound sinc >= 1-t^2/6 directly.
N=32768
cost=arb(0)
bonus=arb(0)
for j in range(N):
    x=arb(2*j+1,1)/(2*N)
    t=pi*x/2
    y=A*t.sin()+B*(3*t).sin()
    cost+=y.sinh()
    if j==0:
        bonus+=A*(1-F(arb(1)/N)**2/6)
    else:
        # sinc is decreasing on [0,pi]. Use the right endpoint.
        u=F(arb(j+1)/N)
        bonus+=(A+B*(arb(j)/N)**2)*u.sin()/u
cost*=pi/N
bonus/=N
assert cost<arb("3.060") and bonus>arb("1.170")
print("Upper bound for cost", cost.upper().str(10))
print("Lower bound for bonus", bonus.lower().str(10))
# s in [0,pi/2]. Over each cell, maximize the lit count on
# the left and the shadow bound on the right.
L=1024
for j in range(L):
    lo=pi*j/(2*L)
    hi=pi*(j+1)/(2*L)
    # Obtain w with F(w) > hi/2 by integer bisection.
    l,r=0,2**32
    while r-l>1:
        u=(l+r)//2
        if F(arb(u)/2**32)>hi/2:
            r=u
        else:
            l=u
    w=arb(r)/2**32
    assert F(w)>hi/2 and w<1
    upper=(4-2*(lo/2).sin()+(cost-bonus)/(-w.log()))/(2*pi)
    assert upper<arb("0.987"), (j,upper)
print("All",L,"cells give a fraction strictly below 0.987")

# Check several instances of the elementary prime construction.
for p in [269,277,293,311,701,1009]:
    assert all(p%j for j in range(2,isqrt(p)+1))
    n=(p+1)//2
    m=n-1
    assert 3*m*m*10000>99**2*(4*n*n-m*m)
    q=3
    while 3*n*n > (q*q-1)*p:
        a=3*n*n-(q*q-1)*p
        assert 3*isqrt(a//3)**2!=a
        q+=1
    assert 3*n*n < (q*q-1)*p
    print("prime",p,"orders",m,n,"other possible radial indices 3 through",q-1)
