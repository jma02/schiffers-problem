"""Verify a real Hermite-control minor for a fixed annular Dirichlet doublet."""

from fractions import Fraction

from flint import arb, arb_mat, ctx


def ball(value):
    return arb(value.numerator) / value.denominator


def verify():
    ctx.prec = 230
    order = 2
    a = arb(9) / 10

    def radial_determinant(k, n):
        return ((k*a).bessel_j(n)*k.bessel_y(n)
                - (k*a).bessel_y(n)*k.bessel_j(n))

    left, right = Fraction("31.4"), Fraction("31.6")
    base = (arb.pi() / (1-a))**2
    # After multiplying each radial solution by sqrt(r), bound the potential
    # (n^2-1/4)/r^2 on the interval by its infimum and supremum.
    assert ball(left)**2 < base + order**2 - arb(1)/4
    assert ball(right)**2 > base + (order**2 - arb(1)/4)/a**2
    assert 4*base - 1/(4*a**2) > ball(right)**2
    left_sign = radial_determinant(ball(left), order)
    assert left_sign*radial_determinant(ball(right), order) < 0
    for _ in range(135):
        midpoint = (left + right) / 2
        value = radial_determinant(ball(midpoint), order)
        assert value < 0 or value > 0
        if value * left_sign > 0:
            left = midpoint
        else:
            right = midpoint
    k = ball(left).union(ball(right))
    pi = arb.pi()

    def transfer(n):
        return -2/(pi*radial_determinant(k, n))

    # Two points, complex outer pressure, and its first two derivatives.
    # Controls are the two real coefficients of the six high modes 40...45.
    controls = [(l, transfer(l+order), transfer(l-order)) for l in range(40, 46)]
    rows = []
    for angle in (arb(0), pi/3):
        for derivative_order in range(3):
            real_row, imag_row = [], []
            for l, positive, negative in controls:
                amplitude = (positive + negative) * l**derivative_order
                phase = (positive - negative) * l**derivative_order
                shifted_angle = l * angle + derivative_order * pi/2
                cosine, sine = shifted_angle.cos(), shifted_angle.sin()
                real_row.extend((amplitude*cosine, -amplitude*sine))
                imag_row.extend((phase*sine, phase*cosine))
            rows.extend((real_row, imag_row))
    determinant = arb_mat(rows).det()
    assert determinant < 0 or determinant > 0
    print("Isolated order-two shell frequency:", k.str(15))
    print("12 by 12 real Hermite response determinant:", determinant.str(12))


if __name__ == "__main__":
    verify()
