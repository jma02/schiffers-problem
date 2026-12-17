"""Rational certificate for the heat trace bound in three dimensions.

All decimal endpoints below are lower bounds, not rounded root estimates.
Only the Python standard library is needed.
"""
from fractions import Fraction as Q

t = Q(17, 8)
R = Q(130843, 100000)
target = Q(224, 100)
assert R**3 > target


def arctan_inv(q, n):
    return sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n))


pi_hi = Q('3.141592654')
assert 16*arctan_inv(5, 9)-4*arctan_inv(239, 4) < pi_hi
assert 16*arctan_inv(5, 8)-4*arctan_inv(239, 5) > 3


def exp_bounds(x):
    # Taylor theorem for exp(-x) on x >= 0.
    assert x >= 0
    step = total = Q(1)
    for i in range(1, 82):
        step *= -x/i
        total += step
    return total, total-step


def normalized_sign(l, x):
    # Double-factorial multiple of j_l(x) / x**l.
    step = total = Q(1)
    for i in range(1, 42):
        step *= -x*x/(2*i*(2*l+2*i+1))
        total += step
    assert x <= 12 and x*x < 2*42*(2*l+85)
    if total > 0:
        return 1
    assert total-step < 0
    return -1


# Endpoints in units of 10^(-5), interval width two units.
roots = [
    [314159, 628318, 942477],
    [449340, 772525, 1090412],
    [576345, 909501],
    [698793, 1041711],
    [818256, 1170490],
    [935581],
    [1051283],
    [1165703],
    []
]
scale = 100000
shells = 0
head = Q(0)
for l, row in enumerate(roots):
    # The first zero increases with l. The preceding first lower
    # endpoint, or 3 for l=0, is therefore strictly before it.
    prev = Q(roots[l-1][0], scale) if l else Q(3)
    sign = 1
    for left in row:
        lo, hi = Q(left, scale), Q(left+2, scale)
        assert 0 < lo-prev < 6
        assert normalized_sign(l, (prev+lo)/2) == sign
        assert normalized_sign(l, lo) == sign
        sign *= -1
        assert normalized_sign(l, hi) == sign
        prev = hi
        head += (2*l+1)*exp_bounds(t*(lo/(R*pi_hi))**2)[1]
        shells += 2*l+1
    assert 0 < 12-prev < 3
    if row:
        # Even when the last root is just below 12, use the lower
        # bracket endpoint for the distance to that root.
        assert 12-Q(row[-1], scale) < 3
    assert normalized_sign(l, Q(12)) == sign

# At time a the free diagonal bound is |B|/(4*pi*a)^(3/2)
# = R^3 pi^2/(6 a) * sqrt(pi/a).
a = t/10
s = Q(77, 20)
assert s*s*a > pi_hi
free = R**3 * pi_hi**2 * s/(6*a)
tail = free*exp_bounds((t-a)*(12/(R*pi_hi))**2)[1]
assert 0 < tail < Q(1, 100000)

# Lower trace from five eigenvalues <= 1 plus the integrated tail.
b4 = Q(16, 9)*Q(35, 128)*Q(3, 7)**4
b5 = -Q(16, 9)*Q(7, 256)*Q(3, 7)**5
gain = Q(3, 7)+Q(45, 49)/t+12*b4/t**2+60*b5/t**3
low = 5*(exp_bounds(t)[0]+gain*exp_bounds(7*t/3)[0])
assert gain > 0 and low > head + tail


def interval(x):
    k = (10**8*x).__floor__()
    return f"({k}/10^8, {(k+1)}/10^8)"


print("Root intervals checked:", sum(map(len, roots)), "modes:", shells)
print("R^3 =", R**3)
print("Ball finite sum in", interval(head))
print("Ball tail bound in", interval(tail))
print("Heat lower bound in", interval(low))
print("Certified margin in", interval(low-head-tail))
