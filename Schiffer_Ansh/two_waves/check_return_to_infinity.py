"""Exact divided differences and intersection checks for the return path."""
from fractions import Fraction as F

# Explicit coincident maps with a repeated pole. A real ray from r to
# infinity gives a path in the parameter plane. It can be perturbed
# at isolated critical points and at s = 10.
r = F(1,10)
s = 1/r
for m in range(2,61):
    c = s / ((-r)**(-m) - (s-r)**(-m))
    assert c / (-r)**m == s+c/(s-r)**m
    assert m*abs(c)/(1-r)**(m+1) < 1
    assert abs(c) < 2*r**(m-1)
    assert 2*m*r**(m-1)/(1-r)**(m+1) <= F(400,729)

# CCW circles cross a rightgoing path with signed count equal to
# winding at end minus winding at start. Outgoing crossing is -1.
def signed(a,h,origin=r):
    return int(a-h > origin) - int(a+h > origin)

rim = signed(0,1)
zero = signed(0,r/4)
pole = signed(r,r/4)
both = signed(0,3*r)
assert (rim,zero,pole,both) == (-1,0,-1,-1)
for a in range(-8,9):
    for b in range(-8,9):
        for d in range(-8,9):
            n0 = a+d
            nr = b+d
            # I_rim enters with +n0, the three I_loop with minus.
            coefficient = n0*rim - (a*zero+b*pole+d*both)
            assert coefficient == nr-n0
            assert (coefficient==0) == (a==b)
print("59 repeated-pole coincidences and 4913 signed loop words passed.")
