"""Check mesh and capacity estimates. Uses standard Python only."""
from fractions import Fraction
from math import log, pi
for n in range(2,9):
    for j in (3,10,51,250):
        t=Fraction(1,j)
        for a in range(21):
            f=Fraction(a,20)
            g=max(t,min(1-t,f))
            assert abs(f-g)<=t
            mass=g*t**n-t**(n+2)
            assert mass >= t**(n+1)/2
            assert float(t*t/(mass/t**n))/pi**2 <= 2*float(t)/pi**2
for N in (1,2,5,20,100):
    p=[Fraction(i,N*(N+1)//2) for i in range(1,N+1)]
    assert sum(p)==1 and sum(x*x for x in p)>=Fraction(1,N)
    L=8
    target=1/800
    log_t=log(L/2)+N*log(target/L)-1
    assert log(L)+(log_t+log(2/L))/N < log(target)
    for n in range(3,8):
        assert (log(N)+(n-2)*(log(target)-log(N)-1))/(n-2)<log(target)
print("Volume clipping, local Poincare estimate, and disk/ball capacity scalings passed.")
