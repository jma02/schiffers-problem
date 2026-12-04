"""Check chord support, core profile, inradius and meridional volume formulas."""

from fractions import Fraction
from math import comb, cos, hypot, isclose, pi, sin, sqrt


def check_support():
    radius = 1 / (2 * sqrt(2))
    for j in range(1001):
        angle = pi * j / 2000
        height_parameter = sin(angle / 2)
        rho = cos(angle / 2) ** 3
        height = 1.5 * height_parameter - height_parameter ** 3
        support = cos(angle / 2)
        assert isclose(rho * cos(angle) + height * sin(angle), support,
                       rel_tol=0, abs_tol=1e-14)
        assert hypot(rho, height) <= 1 + 1e-14
        assert radius * (1 + sin(angle)) <= support + 1e-14
        assert radius * (1 - sin(angle)) <= cos(angle) + 1e-14

        theta = angle
        for endpoint_angle in (theta, 3 * theta):
            dot = cos(2 * theta) * cos(endpoint_angle) + sin(2 * theta) * sin(endpoint_angle)
            assert abs(dot - cos(theta)) < 1e-14
        # This is the transverse coordinate on the flat extended-line control.
        transverse = cos(theta) / (1 + sqrt(2) * sin(theta))
        assert 0 <= transverse <= 1
        assert abs(transverse * cos(2 * theta) + sin(2 * theta) / sqrt(2) - cos(theta)) < 1e-14
        elevation = min(2 * theta, pi - 2 * theta)
        assert cos(elevation / 2) >= cos(theta) - 1e-14


def volume_fraction(dimension):
    samples = 12000
    endpoint = 1 / sqrt(2)
    step = endpoint / samples

    def integrand(s):
        return (1 - s * s) ** (1.5 * (dimension - 1)) * (1.5 - 3 * s * s)

    total = integrand(0) + integrand(endpoint)
    for j in range(1, samples):
        total += (4 if j % 2 else 2) * integrand(j * step)
    area_ratio = 2 / pi if dimension == 2 else 3 / 4
    return total * step / 3 * area_ratio


if __name__ == "__main__":
    check_support()
    # Integrate the three-dimensional polynomial after s=t/sqrt(2).
    coefficient = sum(
        Fraction((-1)**j * comb(3, j), 2**j)
        * (Fraction(3, 2 * (2*j + 1)) - Fraction(3, 2 * (2*j + 3)))
        for j in range(4)
    )
    assert Fraction(3, 4) * coefficient == Fraction(91, 160)
    planar = 3/16 + 5/(8*pi)
    spatial = 91/(160*sqrt(2))
    assert abs(volume_fraction(2) - planar) < 1e-12
    assert abs(volume_fraction(3) - spatial) < 1e-12
    print(f"Core volume fractions: {planar:.12f} in 2D, {spatial:.12f} in 3D.")
    print("1001 chord, support and inball samples passed.")
