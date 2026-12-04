"""Verify the numerical constants for the 215-component perimeter test."""
from flint import arb, ctx


def verify():
    ctx.prec = 120
    pi = arb.pi()
    mesh = arb(1) / 1000
    max_perimeter = arb(63) / 10
    max_frequency = arb(15) / 2
    # The first positive zero of J0 is in (2.4048, 2.4049).
    # J0'=-J1<0 on this interval and back to 0. For 0<x<=2.405
    # the alternating J1 series gives J1(x)>=(x/2)*(1-x²/8)>0.
    j_lower, j_upper = arb(24048) / 10000, arb(24049) / 10000
    assert j_lower.bessel_j(0) > 0 and j_upper.bessel_j(0) < 0
    assert j_upper**2 < 8
    added_length = 2 * pi * j_lower * arb(8).sqrt() / max_frequency
    count = added_length**2 / (4 * pi * mesh * (max_perimeter + added_length))
    max_test_radius = (mesh**2 + max_perimeter * mesh / pi).sqrt()
    assert count > arb(21535) / 100
    assert max_test_radius < arb(45) / 1000
    assert arb(1) / 10 < j_lower * arb(8).sqrt() / max_frequency
    print("Lower bound on the component count:", count)
    print("Upper bound on the comparison radius:", max_test_radius)


if __name__ == "__main__":
    verify()
