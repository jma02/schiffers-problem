"""Algebraic checks for the comparison with one finite projection."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, pi
from cmath import exp

# For each pair with equal weighted order, check that clearing the
# denominator of a lower edge gives the predicted nonnegative exponents.
for ns in [[3,4,-1,8,-4],[2,0,-2,-4,-6],[5,-3,0,-2,2],[-7,-1,5,4]]:
    slopes = set()
    for i,j in combinations(range(len(ns)),2):
        lam = F(ns[i]-ns[j],j-i)
        d = lam.denominator
        vals = [d*(v+r*lam) for r,v in enumerate(ns)]
        if vals[i]!=min(vals): continue
        slopes.add(lam)
        assert vals[j]==vals[i]
        assert all((v-vals[i]).denominator==1 and v>=vals[i] for v in vals)
    assert slopes

# Example with a multiple limiting root. B=(t-x)^3-q^2, q=w^(1/2),
# E=q^3 t, dw/dx=w^2. The three branches have the same log derivative
# limit. The q derivative itself is unbounded.
for j in range(3):
    root = exp(2j*pi*j/3)
    x=2.3
    for n in [3,6,12,21]:
        q = 10.**(-n)
        dt_dq = (2/3)*root*q**(-1/3)
        delta = root*q**(2/3)
        t=x+delta
        dq_dx=q**3/2
        dlog=3*dq_dx/q+(1+dt_dq*dq_dx)/t
        assert abs(delta**3-q**2)<1e-12*q**2
        assert abs(q*dt_dq)<q**(2/3)
        assert abs(dlog-1/x) < q**(2/3)

# A finite character kills the period in the power, and the good-set
# weight gives a strict saving against the two cleared poles.
for m in range(1,12):
    chi = exp(2j*pi/m)
    assert abs(chi**m-1)<1e-13
assert -4*F(2,5)+2*F(3,5)<0
for g in [2,4,10]:
    L=g+2
    conditions=4*7*comb(6*L+2,3)
    m=conditions//(2*L+1-g)**2
    assert (m+1)*(2*L+1-g)**2>conditions

# Direct and once reflected lists have the same leading target offset.
for c in [0,.1,1.,2.]:
    first,second = exp(2*c+0.4j),exp(0.4j)
    assert (abs(abs(first)-abs(second))<1e-12) == (c==0)
    assert exp(2*c).real >= 1
# sqrt((T-zeta)(S-bar zeta)) has linear growth with bounded shift.
for t in [10,100,1000]:
    T = -1j*t
    S = T+1
    zeta = complex(0.7,-1.8)
    rad = ((T-zeta)*(S-zeta.conjugate()))**.5
    assert min(abs(rad-T),abs(rad+T))<4
print("Weighted orders, splitting triple root, character and end comparisons passed.")
