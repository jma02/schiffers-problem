"""Independent checks for a-finite-number-of-pieces-in-a-thin-layer.md.

Run with Python 3. Standard library only. These tests concern the estimates,
not the inverse problem. The changing aspect ratios use logs to avoid
underflow in the rectangle comparison.
"""
import math
from itertools import product
from fractions import Fraction as Q

pi = math.pi


def log_sinh(x):
    return x - math.log(2) + math.log(-math.expm1(-2*x))


def log_mass(D, s_over_w):
    x = pi * s_over_w
    return log_sinh(D*x) - log_sinh((2*D+2)*x)


def log_lower(D, s_over_w):
    return math.log(D/(2*D+2)) - pi*(D+2)*s_over_w


# Rectangle Dirichlet data 1 on the lower edge and 0 on the other
# three. At the chosen point this is the alternating odd Fourier series.
# Each partial sum ending with a negative term is a lower bound.
for D in (8, 10, 24, 100):
    for n in range(-7, 9):
        k = 10.0**n
        assert log_mass(D, k) >= log_lower(D, k) - 1e-5*max(1, k)
        lower = sum((-1)**j * 4/pi/(2*j+1) *
                    math.exp(log_mass(D, k*(2*j+1))-log_mass(D, k))
                    for j in range(4096))
        assert 1-2e-4 <= lower < 1.28

# At r in [0,1), and offset theta outside a centered arc of length l,
# the least distance is obtained at theta=l/2.
worst = 0
for l in [1e-7, 1e-4, 0.05, 0.4, 1, 2, pi, 5, 2*pi]:
    for r in [i/500 for i in range(500)] + [1-1e-12]:
        dist2 = (1-r)**2 + 4*r*math.sin(l/4)**2
        normalized = (1+r)*min(1, l*l)/dist2
        worst = max(worst, normalized)
        assert normalized <= 20

# Number of points lost by cutting a circle at B places and discarding
# both extreme points of each open interval. Test all occupancy patterns.
patterns = 0
for B in range(1, 6):
    for counts in product(range(8), repeat=B):
        total = B + sum(counts)  # also put a point at every cut
        middle = sum(max(0, n-2) for n in counts)
        assert total-middle <= 3*B
        patterns += 1

# Analytic toy pair. The two one-sided inequalities at a middle point
# force equality as q approaches G2/G1 from the left and right.
for x in range(-4, 5):
    G1, G2 = 1+x*x, x*(1+x*x)
    for p1, p2 in product(range(-6, 7), repeat=2):
        lo, hi = Q(x)-Q(1, 100), Q(x)+Q(1, 100)
        if p2-lo*p1 >= 0 and p2-hi*p1 <= 0:
            assert p1*G2 == p2*G1

print("Poisson factor maximum on grid:", round(worst, 6))
print("cyclic occupancy patterns checked:", patterns)
for exponent in (1, 1.5, 1.75, 2, 2.25):
    costs = []
    for j in (2, 4, 6, 8):
        s = 10.0**-j
        w = s**exponent
        costs.append(-s*log_lower(8, s/w))
    if exponent < 2:
        assert costs[-1] < costs[0]/20
    elif exponent == 2:
        assert abs(costs[-1]-10*pi) < 1e-6
    else:
        assert costs[-1] > 20*costs[0]
    print("w=s^%g, scaled log loss" % exponent, *(f"{z:.5g}" for z in costs))
