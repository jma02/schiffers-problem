"""Scale checks for pieces-at-arbitrarily-many-scales.md.

Standard Python. These checks do not approximate the scattering equation.
"""
import math
from fractions import Fraction as Q


def costs(pieces):
    """Integral of the maximum term in (3), and the sum in (2).

    Between consecutive sizes the maximum is max(A,B/t**2).
    Integrate those two elementary expressions at their crossing.
    """
    bins = {}
    per_size = {}
    for s, w in pieces:
        assert 0 < w <= s
        _, j = math.frexp(s)
        # A power of two belongs at the closed right edge.
        if math.ldexp(1., j-1) == s:
            j -= 1
        assert 2**(j-1) < s <= 2**j
        bins[j] = max(bins.get(j, 0), s*s/w)
        per_size[s] = max(per_size.get(s, 0), s/w)
    edges = [0.] + sorted(per_size) + [math.inf]
    value = 0.
    for x, y in zip(edges, edges[1:]):
        A = max((p for s, p in per_size.items() if s >= y), default=0.)
        B = max((p*s*s for s, p in per_size.items() if s <= x), default=0.)
        if not A:
            value += B/x
        elif not B:
            value += A*(y-x)
        else:
            z = min(y, max(x, math.sqrt(B/A)))
            value += B*(1/x-1/z) + A*(y-z)
    dyadic = sum(bins.values())
    assert 0 < value <= 4*dyadic*(1+1e-12)
    return value, dyadic


def sample(start, case):
    # Several different widths per octave, arbitrary aspect ratios.
    row = []
    for j in range(start, 2*start):
        for q in (0.51, 0.75, 1.):
            s = math.ldexp(q, -j)
            if case == "power":
                w = s**1.75
            elif case == "log":
                w = s*s*j*j
            elif case == "border":
                w = s*s*j
            else:
                raise ValueError(case)
            row.append((s, w))
    return row


for kind in ("power", "log", "border"):
    out = []
    for n in (16, 32, 64, 128):
        pieces = sample(n, kind)
        v, d = costs(pieces)
        assert costs(pieces*11) == (v, d)
        out.append((v, d))
    print(kind, "integral and sum:", " ".join(f"({v:.5g}, {d:.5g})"
                                               for v, d in out))
    if kind == "border":
        assert out[-1][0] > out[0][0]*0.8
    else:
        assert out[-1][0] < out[0][0]/5

# Slow change bounds on a half/double interval. There L is at least
# 1/4 its center value. A displacement K^2*r*L(r) changes rho by
# at most 4*r/K. The exponential cost log derivative is <= 4/K^2
# on distances measured in units of r.
for K in range(16, 129):
    assert Q(4, K) <= Q(1, 4)
    assert Q(1, 2)*K**3*Q(1, 4) > K**2
    assert K*2*2*Q(1, K**3) == Q(4, K**2)

# A discretized decreasing bound in (15). Check the left-endpoint
# correction and integrated tail for several starting levels.
values = [8, 8, 7, 6, 6, 5, 4, 1, 1, 1]
b = lambda t: sum(v > t for v in values)
for start in range(8):
    for step in (Q(1, 10), Q(2, 3), Q(5, 4)):
        distance = sum(b(start+k*step) for k in range(100))
        upper = b(start) + sum(max(0, v-start) for v in values)/step
        assert distance <= upper
print("scale variation and growth iteration checks passed")
