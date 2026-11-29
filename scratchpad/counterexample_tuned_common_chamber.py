"""Check disk comparisons for an exactly tunable rotational intersection chamber."""

from fractions import Fraction as F
from math import factorial


def j_interval(n, x, terms=36):
    """Alternating series, truncated after the terms are decreasing."""

    def term(m):
        return (x / 2) ** (2 * m + n) / (factorial(m) * factorial(m + n))

    assert (x / 2) ** 2 < (terms + 1) * (terms + 1 + n)
    s = sum((-1) ** m * term(m) for m in range(terms))
    t = s + (-1) ** terms * term(terms)
    return min(s, t), max(s, t)


def check():
    pi_lo, pi_hi = F("3.14159"), F("3.14160")
    a, b, c, d = map(F, ("3.83170", "3.83171", "7.01558", "7.01559"))
    assert j_interval(1, a)[0] > 0 and j_interval(1, b)[1] < 0
    assert j_interval(1, c)[1] < 0 and j_interval(1, d)[0] > 0
    assert d < 3 * pi_lo
    inner_disk, outer_disk = F(".99998"), F("1.00002")
    def f(r, h):
        return h * r**10 + 10000 * (r**2 - 1) - 1
    assert f(inner_disk, F("1.2")) < 0 < f(outer_disk, F(".8"))
    k_lo, k_hi = a / outer_disk, b / inner_disk
    target_lo, target_hi = c / k_hi, d / k_lo
    # Full circle coverage by the ten rotated copies of the wider sector.
    s_lo, s_hi = F("1.824"), F("1.838")
    step = F(1, 10**50)
    h = 140 * pi_lo / 180 - F(".44")
    frac = (pi_hi / 10 / h) ** 80
    assert frac < F(1, 10**62)
    # The exact radius is s+(21-s)/2*(1-(1-frac)^(1/80)).
    assert (21 - s_lo) * frac / 2 < step
    assert s_lo + step < target_lo < target_hi < s_hi
    assert k_hi * s_hi < 9
    # For the full interval of s, use worst-case radial contribution at s_hi.
    from counterexample_implicit_oval_passages import certify_wide_gates

    certify_wide_gates(s_hi)
    assert s_hi < F("1.86") and F("4.04") < (21 + s_lo) / 2
    print("Required radius j_1,2/k in", float(target_lo), float(target_hi))
    print(
        "Ten-rotation common chamber differs from its inner disk in radius by <",
        float(step),
    )
    print("Exact common-chamber tuning bracket:", float(s_lo), float(s_hi))


if __name__ == "__main__":
    check()
