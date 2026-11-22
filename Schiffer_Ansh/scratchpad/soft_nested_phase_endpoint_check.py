"""Exact rational bounds for the 3D soft balls of radii 1 and 5/2 at k=1."""

from fractions import Fraction as Q


def coefficients(degree):
    result = [1]
    for m in range(degree):
        numerator = result[-1] * (2*m+1) * (degree*(degree+1)-m*(m+1))
        denominator = 2*(m+1)
        value, remainder = divmod(numerator, denominator)
        assert remainder == 0
        result.append(value)
    return result


def partial_speed(r, powers, precision):
    t = 1/(r*r)
    lo = hi = 0
    for degree, coef in enumerate(powers):
        den = 0
        for c in reversed(coef):
            den = den*t + c
        value = (2*degree+1)*precision/den
        lo += value.numerator//value.denominator
        hi += -(-value.numerator//value.denominator)
    return Q(lo, precision), Q(hi, precision)


def certificate():
    a, b = Q(1), Q(5, 2)
    cutoff, cells, precision = 24, 128, 1 << 40
    powers = [coefficients(l) for l in range(cutoff+1)]
    step = (b-a)/cells
    speeds = [partial_speed(a+j*step, powers, precision) for j in range(cells+1)]
    lo = step*sum(s[0] for s in speeds[:-1])
    hi = step*sum(s[1] for s in speeds[1:])
    # The m=2 coefficient and its telescoping rational tail.
    hi += (b-a)*Q(8, 3)*b**4/(cutoff*(cutoff+2))
    # 333/106 < pi < 355/113. Output is Delta Phi / (2*pi).
    result = lo/Q(355, 113), hi/Q(333, 106)
    assert 2 < result[0] < result[1] < 3
    display_scale = 10**4
    low_display = result[0]*display_scale
    high_display = result[1]*display_scale
    low_integer = low_display.numerator//low_display.denominator
    high_integer = -(-high_display.numerator//high_display.denominator)
    print(f'{low_integer/display_scale:.4f} < DeltaPhi/(2pi) < {high_integer/display_scale:.4f}')
    return result


if __name__ == '__main__':
    certificate()
