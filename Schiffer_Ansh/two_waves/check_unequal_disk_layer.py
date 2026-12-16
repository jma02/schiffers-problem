"""Checks for shrinking-layers-with-unequal-disks.md.

Standard Python only. The symbolic inequalities use rational arithmetic.
The finite row experiment tests the scale selection independently of the
scattering problem. It is not a numerical test for exact equality.
"""
from fractions import Fraction as Q
import math

# For a nearby disk with s_j/s_i <= 1.1, the lower estimate on tangential
# distance divided by s_i+s_j can be weakened from sqrt(3)/2 to 4/5.
assert Q(4, 5)**2 < Q(3, 4)
assert Q(4, 5)*(1 + Q(11, 10)) - Q(11, 10) > Q(1, 2)
# For the two exponential parts of the barrier, the scaled potential may
# be as large as lambda^2/2. The constant part then works too.
assert -1 + Q(1, 4) + Q(1, 2) < 0
# In the mean estimate take B=64*4^(1/M) for unit power constant.
# The bad strip then occupies at most 4/(64*pi) of a disk.
assert Q(4, 64*3) < Q(1, 8)
assert Q(1, 4) + Q(2, 8) < 1
# For T=s*(L^2+2L+2) and L'= -1/s, T' has coefficients of (1,L,L^2).
assert tuple(a-b for a, b in zip((2, 2, 1), (2, 2, 0))) == (0, 0, 1)
print("Separation, comparison and mean inequalities checked")


def L(s):
    return 1-math.log(s)


def T(s):
    return s*(L(s)**2 + 2*L(s) + 2)


def invT(t):
    # Monotone bisection. These iterations resolve all tested scales.
    l, h = 0., t
    for _ in range(90):
        m = (l+h)/2
        if T(m) > t:
            h = m
        else:
            l = m
    return (l+h)/2


def row(exponent):
    # Radius of the reference circle is one. Small angular spacings are
    # computed with half angles to avoid cancellation in the cosine law.
    r = 10.**(-exponent)
    floor = r*1.e-56
    disks = []
    for group in range(16):
        for j in range(20):
            s = r*10.**(-((j*13+group) % 55))
            x = group*.08 + 2.3*r*j
            shift = .5*s*(-1)**(j+group)
            disks.append((x, s, shift))

    def scale(x):
        return invT(max(T(floor), max(T(s)-abs(t-x) for t, s, _ in disks)))

    selected = 0
    lipschitz = 1/L(r)**2
    for i, (x, s, shift) in enumerate(disks):
        rho = scale(x)
        assert rho >= s*(1-1.e-10) and rho <= r*(1+1.e-10)
        if rho <= s*(1+1.e-10):
            selected += 1
            for j, (y, t, offset) in enumerate(disks):
                if j == i or abs(x-y) > .1:
                    continue
                # Clearance from the radial line, plus a direct disjointness test.
                assert abs((1+offset)*math.sin(x-y))-t > .5*s
        for y, t, offset in disks[:i]:
            dsq = (shift-offset)**2 + 4*(1+offset)*(1+shift)*math.sin((x-y)/2)**2
            assert dsq > (s+t)**2
        for pos in (x-2*s, x, x+2*s):
            value = scale(pos)
            assert value >= s*(1-1.e-10) - lipschitz*abs(x-pos)
            assert 3*value >= 2*s
            assert abs(rho-value) <= lipschitz*abs(x-pos)+1.e-12*r
    assert 0 < selected < len(disks)
    print("largest radius", r, "disks", len(disks), "selected", selected)


for exponent in (5, 7, 9):
    row(exponent)
