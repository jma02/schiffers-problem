"""Numerical inequalities and finite arc bookkeeping for the layer lemma.

Run with python-flint available. The PDE and separation arguments are
analytical and are given in sign-changes-through-a-surrounding-layer.md.
"""

from check_center_value import a, b, arb, gap


def length(s):
    return arb.pi() / (2 * (1 + 1 / (4 * s**2)).sqrt())


c = b*b/a
outer = c + length(c)
assert arb("34.47097") < c < arb("34.47098")
assert arb("36.04160") < outer < arb("36.04161")
assert c < 11*arb.pi() < 36 < outer < 23*arb.pi()/2
s0 = arb("34.46")
assert b < s0 < c and 36 < s0 + length(s0)
for order in (1, 20):
    assert abs(gap(order, a, c)) > 0


def check_arcs(m):
    # Start at the right cap, then go along the upper semicircle.
    right = [1]
    upper = [(-1)**j for j in range(1, m)]
    left = [(-1)**m]
    arcs = right + upper + left + upper[::-1]
    assert len(arcs) == 2*m
    for i, sign in enumerate(arcs):
        assert arcs[i-1] == -sign
        if sign == left[0] and i != m:
            lo, hi = sorted([i, m])
            assert -sign in arcs[lo+1:hi]
            assert -sign in arcs[hi+1:] + arcs[:lo]
    retained = arcs[m+2:] + arcs[:m]
    assert len(retained) == 2*m-2
    assert all(v == -retained[i-1] for i, v in enumerate(retained))
    return len(retained)


for m in range(2, 101):
    check_arcs(m)
assert check_arcs(22) == 42 > 2*20
print("c =", c, "c + L(c) =", outer)
print("36 < 34.46 + L(34.46) =", s0 + length(s0))
print("Checked 42 strict signs against a maximum of 40 zeros.")
