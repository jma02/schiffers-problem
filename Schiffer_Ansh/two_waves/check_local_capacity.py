"""Finite checks of identities used in the local capacity argument."""
from fractions import Fraction as Q
from math import log,pi,sin

for j in range(1,26):
    w=Q(j,26)
    u=Q(j-6,11)
    psi=Q(4-j,3)
    du,dw,dp=Q(3-j,13),Q(j+7,4),Q(-1-j,11)
    left=(w*du-u*dw)*(dp/w-psi*dw/w**2)
    right=du*dp-dw*(du*psi/w+u*dp/w-u*psi*dw/w**2)
    assert left==right
    assert (2*w-1)*u*psi/w+(1-w)*u*psi/w==u*psi
    s=Q(j,110)
    assert (4+s*s)/5<1
    assert s*s*(1-Q(1,2))/5==s*s/10
print("weak equation cancellation and comparison constants checked")

for n in (12,36,100,300,2000,4000):
    # Logarithmic cutoff equal to one inside twice exp(-n).
    L=n-log(2)
    energy=2*pi/L
    # Integral of 2*pi*t^2 exp(-2t) for positive t is pi/2.
    l2_bound=pi/(2*L*L)+4*pi*2.**(-2*n)
    assert (energy+l2_bound)*n<8
    # Unit mass averaged over the n disks. Uniformly bounded self and
    # off-diagonal bounds for the positive part of the log kernel.
    self_energy=(n+2)/n
    cross=sum(max(0.,-log(sin(pi*j/n))) for j in range(1,n))/n
    assert self_energy+cross<3
print("log cutoff and ring energy bounds checked")

for j in (8,40,120):
    s=2.**(-j)
    for exponent in (0.25,0.5,1.):
        dyadic=sum((l+1)*log(2)*2.**(-l*exponent) for l in range(j,j+500))
        assert dyadic <= 10*(1/exponent+abs(log(s)))*s**exponent
print("logarithmic integrals checked for power bounds")
