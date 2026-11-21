"""Two independent Neumann tests: supporting planes and a thin-neck annulus."""

from math import fsum, log1p, pi, prod, sin, sqrt

from experiment import j, scattering, y


def support_test(a, radius, cutoff=14):
    def degree_term(ell):
        hankel = abs(complex(j(ell, radius), y(ell, radius)))
        next_hankel = abs(complex(j(ell + 1, radius), y(ell + 1, radius)))
        weight = (2 * ell + 1) * abs(scattering("Neumann", ell, a))
        return weight * (next_hankel + (ell + sqrt(ell * (ell + 1))) * hankel / radius)

    low = fsum(degree_term(ell) for ell in range(cutoff + 1))
    ell = cutoff + 1
    const = a**2 / radius * (1 / a + a) * (1 + 4 / radius)
    majorant = const * (ell + 1)**2 * a**ell / prod(range(1, 2 * ell, 2))
    ratio = ((ell + 2) / (ell + 1))**2 * a / (2 * ell + 1)
    assert radius >= a and ratio < 1
    tail = majorant / (1 - ratio)
    assert fsum(degree_term(n) for n in range(ell, ell + 6)) < tail
    return low, tail


def midpoint(f, a, b, count):
    step = (b - a) / count
    return step * fsum(f(a + (n + 0.5) * step) for n in range(count))


def annular_quotient(eps, count):
    width = sqrt(eps)

    def gap(theta):
        return eps + 0.1 * sin(1.5 * theta)**2

    def mass(theta):
        g = gap(theta)
        return g * (1 - g / 2)

    def neck_mass(theta):
        s = (theta + width) / (2 * width)
        return (1 - 3 * s * (1 - s)) * mass(theta)

    # One half-neck and one half-chamber; their six copies have equal integrals.
    energy = 3 / (4 * eps) * midpoint(lambda t: -log1p(-gap(t)), 0, width, count)
    norm = midpoint(neck_mass, 0, width, count) + midpoint(mass, width, pi / 3, count)
    return energy / norm


if __name__ == "__main__":
    print("3D hard ball, ka=2: first pattern only")
    for radius in (4.0, 5.0, 6.0):
        low, tail = support_test(2.0, radius)
        delta = low + tail
        result = f"outer bound {radius / sqrt(1 - delta**2):.6f}" if delta < 1 else "inconclusive"
        print(f"  R={radius:.0f}: delta(0..14)={low:.9f}, tail <= {tail:.2e}, {result}")
        assert (delta < 1) == (radius > 4)

    print("2D analytic annulus: trial Rayleigh quotient, not an eigensolver")
    print("  eps        Q              Q/sqrt(eps)   sqrt(Q)")
    for eps in (1e-4, 1e-6, 1e-8, 1e-10):
        coarse, fine = (annular_quotient(eps, n) for n in (512, 1024))
        print(f"  {eps:.0e}      {fine:.9f}    {fine / sqrt(eps):.6f}     {sqrt(fine):.6f}")
        assert abs(coarse - fine) < 5e-7 * fine
