"""Stress tests for the single-plane-wave arguments. Python 3, standard library."""

from cmath import exp, phase
from math import cos, floor, fsum, isclose, pi, prod, sin, sqrt


def j(ell, x):
    """Regular spherical Bessel function; series for the modest x used here."""
    term = x**ell / prod(range(1, 2 * ell + 2, 2))
    terms = [term]
    for p in range(1, 50):
        term *= -x * x / (2 * p * (2 * ell + 2 * p + 1))
        terms.append(term)
    return fsum(terms)


def y(ell, x):
    """Irregular spherical Bessel function; upward recurrence."""
    prev = -cos(x) / x
    if ell == 0:
        return prev
    curr = (prev - sin(x)) / x
    for n in range(1, ell):
        prev, curr = curr, (2 * n + 1) * curr / x - prev
    return curr


def traces(bc, ell, x):
    if bc == "Dirichlet":
        return j(ell, x), y(ell, x)
    if bc == "Neumann":
        return tuple(ell / x * f(ell, x) - f(ell + 1, x) for f in (j, y))
    raise ValueError(bc)


def scattering(bc, ell, radius):
    jr, yr = traces(bc, ell, radius)
    return -jr / complex(jr, yr)


def bisect(f, left, right):
    fleft = f(left)
    if not fleft * f(right) < 0:
        raise ValueError(f"no sign change on [{left}, {right}]")
    for _ in range(60):
        mid = (left + right) / 2
        fmid = f(mid)
        if fmid == 0 or mid in (left, right):
            return mid
        if fleft * fmid < 0:
            right = mid
        else:
            left, fleft = mid, fmid
    return (left + right) / 2


def matched_shells(bc):
    a = 2.0
    ja, ya = traces(bc, 1, a)

    def det(radius):
        jb, yb = traces(bc, 1, radius)
        return ja * yb - ya * jb

    # Force an annular eigenfunction at k=1 with spherical harmonic degree 1.
    b = bisect(det, 5.0, 6.0)

    def gap(ell):
        return abs(scattering(bc, ell, a) - scattering(bc, ell, b))

    high = floor(b) + 1
    print(f"{bc}: a={a:.3f}, b={b:.12f}, |c_1(a)|={abs(scattering(bc, 1, a)):.6f}")
    for ell in (0, 1, 2, high, 14):
        print(f"  degree {ell:2d}: |c_l(a)-c_l(b)| = {gap(ell):.6e}")
    rms = sqrt(fsum((2 * ell + 1) * gap(ell) ** 2 for ell in range(15)))
    print(f"  plane-wave far-field RMS, degrees 0..14 only: {rms:.9f}")

    assert abs(scattering(bc, 1, a)) > 0.01 and gap(1) < 1e-12
    assert high > b and gap(high) > 1e-4 and rms > 1.0


def broken_symmetry():
    # At the equator, w = j_0(r) + eps*j_5(r)*cos(5*phi). The full
    # angular factor is sin(colatitude)^5*cos(5*phi), a spherical harmonic.
    eps = 0.2
    print(f"Deformed Dirichlet nodal surface: eps={eps}, k=1")
    print("  phi        zero radius       full trace       projected n=0 trace")
    for phi in (0, pi / 10, pi / 5):
        def field(r):
            return j(0, r) + eps * j(5, r) * cos(5 * phi)

        r = bisect(field, 3.0, 3.3)
        print(f"  {phi:.6f}   {r:.12f}   {field(r): .3e}       {j(0, r): .6e}")
        assert abs(field(r)) < 1e-14
        if phi == 0:
            assert abs(j(0, r)) > 1e-3


def gradient_rank(cutoff):
    # At x=r*omega with omega perpendicular to d, t=omega.d=0.
    # Track P_l(0) and P_l'(0)=l*P_{l-1}(0) for the meridional derivative.
    legendre = [1.0, 0.0]
    for ell in range(1, cutoff):
        legendre.append(-ell / (ell + 1) * legendre[ell - 1])
    c = [scattering("Neumann", ell, 2.0) for ell in range(cutoff + 1)]
    far = -1j * sum((2 * ell + 1) * cl * legendre[ell] for ell, cl in enumerate(c))
    rows = []
    for turns in (3, 30, 300):
        r = 2 * pi * turns + pi / 2 - phase(far)
        e = exp(1j * r) / r
        hankel = [-1j * e, -(1 + 1j / r) * e]
        for ell in range(1, cutoff + 1):
            hankel.append((2 * ell + 1) / r * hankel[ell] - hankel[ell - 1])
        z_d, z_omega = 1 + 0j, 0j
        for ell, cl in enumerate(c):
            weight = (2 * ell + 1) * 1j**ell * cl / 1j
            if ell:
                z_d += weight * hankel[ell] * ell * legendre[ell - 1] / r
            dh = ell / r * hankel[ell] - hankel[ell + 1]
            z_omega += weight * dh * legendre[ell]
        rows.append((r, r * (z_d.conjugate() * z_omega).imag))
    return abs(far), rows


def enclosure_certificate(a, radius=4.0, cutoff=14):
    low = fsum(
        (2 * ell + 1) * abs(scattering("Dirichlet", ell, a))
        * abs(complex(j(ell, radius), y(ell, radius)))
        for ell in range(cutoff + 1)
    )
    first_omitted_bound = a ** (cutoff + 1) / prod(range(1, 2 * cutoff + 2, 2))
    tail = (a / radius) * first_omitted_bound / (1 - a / (2 * cutoff + 3))
    return low, tail


def check_radial_functions():
    for x in (2.0, pi, 5.5, 7.0):
        assert isclose(j(0, x), sin(x) / x, rel_tol=1e-13, abs_tol=1e-15)
        for ell in (0, 1, 2, 6, 14):
            jl, yl = traces("Dirichlet", ell, x)
            dj, dy = traces("Neumann", ell, x)
            assert isclose(jl * dy - dj * yl, x**-2, rel_tol=2e-13)


if __name__ == "__main__":
    check_radial_functions()
    for boundary in ("Dirichlet", "Neumann"):
        matched_shells(boundary)
    broken_symmetry()
    amplitude, data = gradient_rank(18)
    _, refined = gradient_rank(24)
    print(f"Hard sphere, perpendicular observation: |far field|={amplitude:.9f}")
    for (r, scaled_det), (_, check) in zip(data, refined):
        print(f"  r={r:10.3f}   r*det(Re Z, Im Z)={scaled_det:.9f}")
        assert isclose(scaled_det, check, rel_tol=1e-12)
    assert isclose(data[-1][1], amplitude, rel_tol=2e-3)
    print("Soft-sphere data: enclosure test at R=4 (threshold 1)")
    for a in (1.0, 1.5, 2.0):
        low, tail = enclosure_certificate(a)
        print(f"  a={a:.1f}   degrees 0..14={low:.9f}   omitted tail <= {tail:.3e}")
        if a == 1:
            assert low + tail < 1
