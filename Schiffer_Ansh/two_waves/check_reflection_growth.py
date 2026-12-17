"""Scale and barrier checks for growth on reflected tiles."""
from fractions import Fraction as F
from math import log, sqrt

for beta in [F(1,9),F(1,3),F(12,25),F(49999,100000)]:
    theta=(1+2*beta)/2
    assert 0<2*beta<theta<1
    # Short-list loss is summable on geometrically increasing heights.
    assert 2**float(theta-1)<1
    for p in [1,3,40,200]:
        tau=F(1,4*p)
        assert p*tau<1
        assert (5//tau+1)*tau>4

# Hyperbolic arclength outside the horoball and cylindrical length
# inside each dominate horizontal displacement in the normalized chart.
for y in [0.01,0.3,1,2,40,1e5]:
    for dx in [-11,-1,0.1,2.7]:
        for dy in [-7,0,4.3]:
            length=sqrt(dx*dx+dy*dy)
            assert length/min(1,y)>=abs(dx)
            assert length/min(1,y)>=length/y

# Example on a disk: V=(1-r^2)/4 is the potential of unit area,
# W=-log r is harmonic off 0. Extend U=V-W by zero at the rim.
# Its outgoing derivative there is -1/2+1, so the seam adds
# a negative measure to Delta U.
for n in range(1,1001):
    r=n/1000
    u=(1-r*r)/4+log(r)
    assert u<=0
    assert -r/2+1/r>0
assert (-.5+1)>0
print("Reflection growth margins, two cusp metrics and seam derivative sign passed.")
