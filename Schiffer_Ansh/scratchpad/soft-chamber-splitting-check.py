"""Exact Bessel brackets for the degree-one doublet splitting test."""
from fractions import Fraction as F
from math import factorial


def j1_interval(x, stop=48):
    y = x/2
    term = y
    acc = term
    for m in range(1, stop+1):
        term *= -y*y/(m*(m+1))
        acc += term
    next_term = -term*y*y/((stop+1)*(stop+2))
    assert y*y < (stop+1)*(stop+2)
    return min(acc, acc+next_term), max(acc, acc+next_term)


lo, hi = F('3.83170'), F('3.83171')
assert j1_interval(lo)[0] > 0 > j1_interval(hi)[1]
# j_{1,1}>pi and j_{1,2}>2*pi by strict order comparison with J_{1/2}.
z_lo, z_hi = lo*lo, hi*hi
other_lo = 16+128/(16-z_lo)
other_hi = 16+128/(16-z_hi)
assert F('10.63')**2 < other_lo < other_hi < F('10.64')**2
mid = F('10.635')
# |J_1'(x)|<=1 by the integer-order trigonometric integral.
assert j1_interval(mid)[1] + F('0.005') < 0
print("Certified the other possible logarithmic-derivative coincidence is not a J1 root.")
