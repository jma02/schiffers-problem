"""Enclose the accidental radial/order-six triple at unit wavenumber."""

from fractions import Fraction

from flint import arb, ctx


def ball(x):
    return arb(x.numerator) / x.denominator


def determinant(order, a, b):
    return a.bessel_j(order) * b.bessel_y(order) - a.bessel_y(order) * b.bessel_j(order)


def outer_radius(a):
    # For a>=1 the first, second and third radial Dirichlet roots
    # of the normalized initial-value solution occur at widths bounded
    # between j*pi/sqrt(1+1/(4*a*a)) and j*pi.  Thus only root 2 is here.
    lo, hi = a + Fraction('5.5'), a + Fraction('6.3')
    left, right = determinant(0, ball(a), ball(lo)), determinant(0, ball(a), ball(hi))
    assert left < 0 and right > 0
    for _ in range(100):
        mid = (lo + hi) / 2
        sign = determinant(0, ball(a), ball(mid))
        if sign > 0:
            hi = mid
        else:
            assert sign < 0
            lo = mid
    return ball(lo).union(ball(hi))


def order_six_at_radial_zero(a):
    # The second nonradial level is strictly above the pinned second radial
    # one.  The IVP derivative at a is 2/(pi*a)>0, hence sign distinguishes
    # first level above 1 from first level below 1 at this actual radial root.
    return determinant(6, ball(a), outer_radius(a))


def main():
    ctx.prec = 180
    lo, hi = Fraction(1), Fraction(15)
    assert order_six_at_radial_zero(lo) > 0
    assert order_six_at_radial_zero(hi) < 0
    for _ in range(44):
        mid = (lo + hi) / 2
        value = order_six_at_radial_zero(mid)
        if value > 0:
            lo = mid
        else:
            assert value < 0
            hi = mid
    # b=a+L increases by the two fixed-sign radial derivatives in the note.
    print('a0', ball(lo).union(ball(hi)))
    print('b0', outer_radius(lo).union(outer_radius(hi)))


if __name__ == '__main__':
    main()
