"""Check the inward one-mark radius for a physical soft disk at k=1."""

from math import exp, pi

from soft_backscatter_slope_check import bessel_j, hankel_table


def disk_mark(outer_radius, test_radius, modes):
    outer = hankel_table(outer_radius, modes)
    test = hankel_table(test_radius, modes)
    trace_bound = 0.0
    derivative_at_transverse_mark = 0j
    for degree in range(modes + 1):
        multiplicity = 1 if degree == 0 else 2
        outgoing = -(1j**degree) * outer[degree].real / outer[degree]
        trace_mode = (1j**degree) * test[degree].real + outgoing * test[degree]
        trace_bound += multiplicity * abs(trace_mode)
        if degree % 2 == 0:
            wronskian = 2j / (pi * test_radius * test[degree].real)
            mark_factor = (-1) ** (degree // 2)
            derivative_at_transverse_mark += multiplicity * mark_factor * outgoing * wronskian

    flux = abs(derivative_at_transverse_mark)
    phi = bessel_j(0, test_radius)
    radial_bound = test_radius * exp(-trace_bound / (test_radius * phi**2 * flux))
    return trace_bound, flux, radial_bound


if __name__ == "__main__":
    for count in (32, 48, 64, 80, 96):
        print(count, *("%.9g" % number for number in disk_mark(6.0, 1.0, count)))
