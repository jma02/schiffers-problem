"""Check the subcritical spherical Cauchy energy for one plane wave (k=1)."""

from math import cos, fsum, pi, sin


def regular_mode(order, z):
    """Spherical j_l from its convergent ascending power series."""
    first = 1.0
    for index in range(1, order + 1):
        first *= z / (2 * index + 1)
    terms = [first]
    for index in range(1, 70):
        term = terms[-1] * (-z*z) / (2*index*(2*order + 2*index + 1))
        terms.append(term)
        if abs(term) < abs(first)*1e-20:
            break
    return fsum(terms)


def irregular_modes(order, z):
    values = [-cos(z)/z, -cos(z)/z**2 - sin(z)/z]
    for index in range(1, order):
        values.append((2*index + 1)*values[-1]/z - values[-2])
    return values


def energy(a, r, max_order):
    ya, yr = irregular_modes(max_order + 1, a), irregular_modes(max_order + 1, r)
    reduced, direct = [], []
    for ell in range(max_order + 1):
        ja, jr = regular_mode(ell, a), regular_mode(ell, r)
        ha, hr = complex(ja, ya[ell]), complex(jr, yr[ell])
        dj = ell*jr/r - regular_mode(ell + 1, r)
        dh = complex(dj, ell*yr[ell]/r - yr[ell + 1])
        coeff = ja/ha
        u, du = jr - coeff*hr, dj - coeff*dh
        weight = 4*pi*(2*ell + 1)
        # Multiply once before squaring to preserve small factors at large ell.
        reduced.append(weight*(ja/abs(ha))*(ja*(yr[ell]/jr)-ya[ell])/abs(ha))
        direct.append(weight*r*r*(u.conjugate()*(du - dj/jr*u)).real)
    return fsum(reduced), fsum(direct)


if __name__ == "__main__":
    for a, r in [(2, 1.2), (2, 1.8), (2, 2), (2, 2.2), (2, 2.6), (1, 3.15)]:
        reduced, work = energy(a, r, 32)
        coarse, _ = energy(a, r, 16)
        assert abs(reduced-work) < 2e-10 * max(1, abs(reduced))
        assert abs(reduced-coarse) < 2e-10 * max(1, abs(reduced))
        if r < pi:
            assert abs(reduced) < 1e-12 if r == a else reduced*(r-a) > 0
        else:
            assert reduced < 0  # an actual outer free surface beyond its first pole
        print(f"ka={a:.2f} kr={r:.2f} E={reduced:.10f} direct={work:.10f}")
