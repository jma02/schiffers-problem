"""Check the seam cutoff, prefix extension, and concentration estimates."""
from math import ceil, floor, log

for q,eta,power in [(0.1,0.4,2),(0.65,0.05,7),(0.998,1e-4,12)]:
    h=-log(q)/110
    k0=(22+16*power)/(-log(q)-h)
    tau=1/(9*k0*abs(log(eta)))
    assert tau*k0*abs(log(eta))<1/8
    assert 6*power+(4+k0*(h+log(q)))/2 < -2
    assert .75*h+.5*log(q)<0 and h+.1*log(q)<0

for d in (5,9,13,30,113):
    # gamma = 1/d. Small v protects the first a_l positions.
    for l in range(2*d,5000,19):
        a=l//(2*d)
        for v in (0,1,l//(4*d)):
            if 4*d*v<=l:
                assert ceil((l+v)/d)-v>=a
        for v in (l//(4*d)+1,l,2*l+1):
            j=l+v
            assert min(ceil(j/d),v)*5*d>=j

# In a linearizing coordinate put L(z)=lambda*z/(1+(lambda-1)*z).
# xi=0 and L^n has reciprocal 1+(1/z-1)/lambda^n.
lam=0.57
points=(-0.41+0.05j,-0.42+0.04j,-0.43+0.06j)
def term(z,n):
    scale=lam**n
    ts=[scale/(scale+1/w-1) for w in points]
    H0=sum(-1/t for t in ts)
    assert .1 < abs(H0)*scale < 20
    return sum(1/(z-t) for t in ts)/H0

for m in [10,15,40,120,250]:
    z=1j*lam**m
    total=sum(term(z,n) for n in range(1,m+130))
    assert abs(total-log(1/abs(z))/abs(log(lam)))<8
print("Growth thresholds, both prefix ranges and logarithmic concentration passed.")
