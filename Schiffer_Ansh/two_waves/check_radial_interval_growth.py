"""Deterministic checks for radial-intervals-with-arbitrarily-small-gaps.md."""
import math
from fractions import Fraction as Q

# At y near zero the averaging disk sees a small part of the middle band.
assert Q(97, 100) + Q(101, 100)*Q(16, 3000) < Q(99, 100)
# log(3)>1 by e<3, log(12)<3 by e>5/2.
assert Q(101, 100)*Q(9, 10) < Q(97, 100)
assert Q(1+3, 10) < Q(1, 2)
# Integral of log(6/|t|) on a unit segment, including exact endpoint cases.
def primitive(t):
    return t * (1+math.log(6/abs(t))) if t else 0.


def barrier(x, y):
    # Average logarithmic potential on the segment [0,1] on the y axis.
    a = abs(x)
    if a == 0:
        return (primitive(y)-primitive(y-1))/10
    def f(t):
        return t*(math.log(6/math.hypot(a, t))+1)-a*math.atan(t/a)
    return (f(y)-f(y-1))/10


assert abs(barrier(0, .5) - (1+math.log(12))/10) < 1e-12
for ix in range(-25, 26):
    for iy in range(-25, 26):
        x, y = ix/10, iy/10
        assert barrier(x, y) <= (1+math.log(12))/10 + 1e-12
        if max(math.hypot(x, y), math.hypot(x, y-1)) <= 2:
            assert barrier(x, y) >= math.log(3)/10 - 1e-12

# Increasing j may skip many levels, including a jump from one end
# of [0,H] to the other. The bound uses only separation in each range.
delta = math.log(1.01)
trials = 0
for H in [20., 100., 1000.]:
    for stride in [1, 3, 47, 173]:
        for L in [2, 9, 50, 1e4]:
            j = 1.
            total = 0.
            while j <= H-1:
                m = min(j, H-j)
                if m <= L:
                    total += 1/m
                j += stride * delta
            assert total <= 2*(1+math.log(L)/delta)
            trials += 1
print("barrier and", trials, "separated sum checks passed")

# Stress test with H=exp(1/s), w=exp(-1/sqrt(s)). Work entirely in
# log coordinates. Compare s log H with s log L for L=(1/s+1/w)^2.
print("s, s log H, s log L, log(L/H)")
for n in (10, 100, 1000, 10000):
    s = 1/(n*n)
    log_h_loss = 1/s
    log_L = 2*(n + math.log1p(math.exp(-n)/s))
    assert 2/n <= s*log_L+1e-14 <= 2.01/n
    assert log_L < log_h_loss/4
    print(*(f"{a:.7g}" for a in (s, s*log_h_loss,
                                  s*log_L, log_L-log_h_loss)))
