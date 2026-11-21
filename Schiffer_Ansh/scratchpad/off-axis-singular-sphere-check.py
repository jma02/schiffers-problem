"""Checks of three localized angular energies on the unit sphere of directions."""

import math
from fractions import Fraction

PI = math.pi


def monopole_windows(radius, gap, plus, minus):
    """Two opposite residues, using (1+u)/2 and (1-u)/2 windows."""
    t = radius - gap
    b = 2 * radius * t
    a_over_b = 1 + gap**2 / b
    total = 2 * PI / (radius * t) * math.log((radius + t) / gap)
    first = a_over_b * total - 4 * PI / b
    cross = 4 * PI / b * math.asin(1 / a_over_b)
    even = (plus**2 + minus**2) * total + 2 * plus * minus * cross
    odd = (plus**2 - minus**2) * first
    normalization = 2 * (4 * PI) ** 2
    return ((even + odd) / normalization, (even - odd) / normalization)


def test_first_hit_grains():
    sites = [(0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 4), (1, 1, 1)]
    for center, expected, distance_squared in (
        ((1, 1, Fraction(5, 4)), [4], Fraction(1, 16)),
        ((Fraction(1, 2),) * 3, [0, 4], Fraction(3, 4)),
    ):
        distances = [sum((x - y) ** 2 for x, y in zip(center, p)) for p in sites]
        assert min(distances) == distance_squared
        assert [j for j, d in enumerate(distances) if d == min(distances)] == expected
    radius = math.sqrt(3) / 2
    wider, closer = radius * 1e-22, radius * 1e-55
    value1 = monopole_windows(radius, wider, 7, 1)
    value2 = monopole_windows(radius, closer, 7, 1)
    # A difference removes the O(1) cap and cross backgrounds.
    slope = [(b - a) / math.log(wider / closer) for a, b in zip(value1, value2)]
    exact = [a**2 / (8 * PI * radius**2) for a in (7, 1)]
    assert all(math.isclose(a, b, rel_tol=5e-13) for a, b in zip(slope, exact))
    print(f"opposite critical monopoles: measured ratio {slope[0]/slope[1]:.10f}")


def test_dipoles(radius, s):
    """Exact polar integrals of H=(x3,x1) at p=R e3."""
    t = radius - s
    a, b = s**2, 2 * radius * t
    top = a + 2 * b
    # I_j = integral_0^2 w^j/(a+bw)^3 dw, j=0,1,2
    i0 = (a**-2 - top**-2) / (2 * b)
    i1 = (1 / (2 * a) - 1 / top + a / (2 * top**2)) / b**2
    i2 = (math.log(top / a) + 2 * a / top - a**2 / (2 * top**2) - 1.5) / b**3
    zz = 2 * PI * s**2 * (s**2 * i0 + 2 * s * t * i1 + t**2 * i2)
    xx = PI * s**2 * t**2 * (2 * i1 - i2)
    # Off-diagonal vanishes from the azimuthal cosine.
    assert math.isclose(zz, PI / (2 * radius**2), rel_tol=1e-7)
    assert math.isclose(xx, PI / (4 * radius**2), rel_tol=1e-7)
    print(f"rank-two dipoles: scaled diagonal {zz:.9f}, {xx:.9f}")


def test_line(radius, s):
    """A full straight line with logarithmic field, unit log coefficient."""
    t = radius - s
    root = math.sqrt(s * (2 * radius - s))
    # Azimuthal integral at fixed axial cosine u is 2π/(root²+t²u²).
    gram = math.sqrt(s) * 4 * PI * math.atan(t / root) / (t * root)
    limit = PI**2 * math.sqrt(2 * radius) / radius**2
    assert math.isclose(gram, limit, rel_tol=2e-6)
    print(f"anisotropic line: scaled energy {gram:.9f}, limit {limit:.9f}")


def test_focal_capacity_gap():
    # At a=b=1 and confocal parameter tau=1 the reciprocal-capacity deficit
    # is integral_0^1 du/(u²+1)=π/4. Compare a triaxial ellipse as well.
    for a, b in ((1.0, 1.0), (2.0, 1.0)):
        count = 1000
        integrand = lambda u: 1 / math.sqrt((u**2 + a**2) * (u**2 + b**2))
        interior = sum((2 + 2 * (j % 2)) * integrand(j / count)
                       for j in range(1, count))
        gap = (integrand(0) + interior + integrand(1)) / (3 * count)
        enclosure = math.sqrt(1 + a**2)
        # At tau=1 the minimum curvature radius is 1/sqrt(1+a²).
        r = min(1 / enclosure, b / 2)
        lower = 3 * r**4 / (256 * a * b * enclosure**3)
        assert 0 < lower < integrand(1) < gap
        if a == b:
            assert abs(gap - PI / 4) < 1e-12
        print(f"focal semiaxes {a:g},{b:g}: reciprocal-capacity gap {gap:.9f}, universal lower {lower:.9f}")


if __name__ == "__main__":
    test_first_hit_grains()
    test_dipoles(1.7, 1e-9)
    test_line(1.7, 1e-12)
    test_focal_capacity_gap()
