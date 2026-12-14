"""Interval checks for the two circular radial factors beyond b.

Requires python-flint and check_center_value.py.
"""
from check_center_value import a, b, H, dH, arb, slope

initial = {j: H(j, a).conjugate() for j in (1, 20)}


def angle_components(j, x):
    # Common factor sqrt(x) is immaterial. The sign of both entries
    # may be reversed without affecting any test below.
    s = (initial[j]*H(j, x)).imag
    c = (initial[j]*dH(j, x)).imag + s/(2*x)
    norm = (s*s+c*c).sqrt()
    assert norm > 0
    return s/norm, c/norm


def cover(left, right, depth=0):
    x = (left+right)/2
    radius = (right-left)/2
    if any(abs(angle_components(j, x)[0]) > radius for j in (1, 20)):
        return 1, depth
    assert depth < 40
    n, i = cover(left, x, depth+1)
    m, l = cover(x, right, depth+1)
    return n+m, max(i, l)


if __name__ == "__main__":
    assert 26 < b and b < 27 and arb(29)-b < arb.pi()
    def transition(j):
        return -(initial[j]*H(j, b*b/a)).imag/abs(initial[j])/slope(j, a)

    one, twenty = transition(1), transition(20)
    assert arb("0.69") < one and one < arb("0.70")
    assert arb("0.16") < twenty and twenty < arb("0.17")
    print("Transition values for orders 1 and 20", one, twenty)
    end = arb(500)
    count, depth = cover(arb(29), end)
    print("Certified intervals on [29,500]", count, "maximum depth", depth)
    s, c = angle_components(1, end)
    t, d = angle_components(20, end)
    gap = abs(s*d-c*t)
    assert gap > arb("0.98") and gap > arb(401)/end
    print("At 500, absolute sine of phase difference", gap)
