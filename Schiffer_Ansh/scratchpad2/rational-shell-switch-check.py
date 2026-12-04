"""Certify the annular double level and its nonzero flux variation."""

from flint import arb, ctx


def cross_product(order, k):
    inner = k / 2
    return inner.bessel_j(order) * k.bessel_y(order) - inner.bessel_y(order) * k.bessel_j(order)


def verify():
    ctx.prec = 192
    lower = arb('6.81384285313')
    upper = arb('6.81384285314')
    assert cross_product(2, lower) * cross_product(2, upper) < 0
    k = arb('6.813842853135', '5.1e-12')
    assert (4 * arb.pi())**2 - 1 > k**2
    w0 = cross_product(0, k)
    w4 = cross_product(4, k)
    coefficient = 2 / w0 + 6 / w4
    assert coefficient > -24 and coefficient < -23
    print('k in [6.81384285313, 6.81384285314]')
    print('W0', w0.str(12), 'W4', w4.str(12))
    print('2/W0 + 6/W4', coefficient.str(10))


if __name__ == '__main__':
    verify()
