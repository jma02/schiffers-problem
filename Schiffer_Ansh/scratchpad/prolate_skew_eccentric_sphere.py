"""Certify equatorial harmonics of one native eccentric soft sphere column."""

from math import comb, factorial, prod
from fractions import Fraction
from pathlib import Path
import runpy


def equatorial_harmonic_square(degree, order):
    """Return |Y_lm(pi/2, 0)|² for normalized sphere probability measure."""
    if (degree - order) % 2:
        return Fraction(0)
    legendre = Fraction(prod(range(1, degree+order, 2)),
                        prod(range(2, degree-order+1, 2)))
    return Fraction((2*degree+1)*factorial(degree-order), factorial(degree+order)) * legendre**2


def check():
    scratch = next(
        path for path in Path(__file__).resolve().parents
        if (path / "tapered-born-spherical-check.py").is_file()
    )
    sphere = runpy.run_path(str(scratch / "tapered-born-spherical-check.py"))
    arb, acb, ctx = (sphere[name] for name in ("arb", "acb", "ctx"))
    ctx.prec = 640
    size = 9 * arb.pi() / 2
    cutoff = 40
    amplitude = acb(0)
    for degree in range(0, cutoff + 1, 2):
        hankel, regular = sphere["outgoing_and_regular"](size, degree)
        legendre_at_zero = (-1) ** (degree // 2) * arb(comb(degree, degree // 2)) / 2**degree
        amplitude += acb(0, 1) * (2 * degree + 1) * legendre_at_zero * regular / hankel

    # |i(2l+1)j_l/h_l| <= (2l+1) b_l for x<15. The majorant
    # ratio of consecutive terms is 225/(2l+1)^2 for l >= 41.
    first = cutoff + 1
    majorant = Fraction(15 ** (2 * first + 1),
                        prod(range(1, 2 * first + 2, 2)) * prod(range(1, 2 * first, 2)))
    tail = (2 * first + 1) * majorant / (1 - Fraction(225, (2 * first + 1) ** 2))
    assert tail < Fraction(1, 10**22)
    floor = abs(amplitude) - arb("1e-22")
    print("k times equatorial centered amplitude floor", floor)
    assert floor > 1
    for order in (1, 2, 3, 4, 5, 8, 12):
        lower = floor * abs(arb(4).bessel_j(order))
        print("order", order, "absolute dimensionless reading floor", lower)
        assert lower > 0

    # Every unknown obstacle fits in a dimensionless guard sphere of radius 2.
    # g_l and far coefficients use normalized measure dOmega/(4 pi).
    guard = arb(2)
    assert 2 * guard.cos() / guard.sin() > -1
    hankels = [sphere["outgoing_and_regular"](guard, degree)[0]
               for degree in range(41)]
    # At l >= 41 the majorants (2l+1)*2^{2l+2}/((2l-1)!!)^2
    # decrease with ratio 4(2l+3)/(2l+1)^3, below .01.
    excluded = Fraction((2*first+1) * 2**(2*first+2),
                        prod(range(1, 2 * first, 2)) ** 2) / Fraction(99, 100)
    assert excluded < Fraction(1, 10**74)
    pressure_load = (sum((2*l+1)/abs(h)**2 for l, h in enumerate(hankels)) / 4
                     + arb("1e-74")).sqrt()
    trace = arb(5).sqrt() * pressure_load
    print("unrestricted guard trace ceiling", trace)
    for m in range(1, 9):
        norm2 = arb("1e-74")
        for l in range(m, 41, 2):
            # |Y_lm(equator)|^2, normalized with the sphere probability measure
            y2 = equatorial_harmonic_square(l, m)
            norm2 += arb(y2.numerator) / y2.denominator / abs(hankels[l])**2
        ceiling = trace * norm2.sqrt()
        gap = floor * abs(arb(4).bessel_j(m)) - ceiling
        print("order", m, "arbitrary rival ceiling", ceiling, "gap", gap)
        if m == 5:
            assert gap > arb(".25")

    for x_value, tau_value, orders in (("2", "1", (1, 2, 3, 4, 5)),
                                       ("3", "12", (5, 8, 10, 12)),
                                       ("3.1", "40", (8, 10, 12, 15, 18))):
        x, tau = arb(x_value), arb(tau_value)
        assert tau > -x.cos() / x.sin() and tau > 0
        weights = []
        for l in range(41):
            h, j = sphere["outgoing_and_regular"](x, l)
            weights.append(1 / (tau - h.imag / j))
        # For x < 4 the omitted j_l/h_l majorants, multiplied by
        # 2(2l+1), sum below 10^-70, and y_l/j_l is negative on this tail.
        assert h.imag / j < 0
        first_b = Fraction(4**(2*first+1),
                           prod(range(1, 2*first+2, 2)) * prod(range(1, 2*first, 2)))
        assert 2 * (2*first+1) * first_b / (1-Fraction(16,(2*first+1)**2)) < Fraction(1,10**70)
        input2 = sum((2*l+1)*w for l,w in enumerate(weights)) + arb("1e-70")
        for m in orders:
            output2 = arb("1e-70")
            for l in range(m, 41, 2):
                y2 = equatorial_harmonic_square(l, m)
                output2 += arb(y2.numerator) / y2.denominator * weights[l]
            upper = ((1+tau**2)*input2*output2).sqrt()/2
            gap = floor * abs(arb(4).bessel_j(m)) - upper
            print("completed square",x_value, "order",m,"upper",float(upper),"gap",float(gap))
            threshold = {("2", 3): "2.6504", ("3", 8): ".01428",
                         ("3.1", 10): ".0002003"}.get((x_value, m))
            if threshold is not None:
                assert gap > arb(threshold)


if __name__ == "__main__":
    check()
