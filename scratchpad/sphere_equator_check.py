"""Direct plane-wave checks, independent of the exact coefficient enclosures."""

import numpy as np
from scipy.special import eval_legendre, spherical_jn, spherical_yn


def modes(z, r, cutoff, derivative=False):
    ell = np.arange(cutoff+1)
    jp = spherical_jn(ell, z, True)
    c = -jp/(jp+1j*spherical_yn(ell, z, True))
    j = spherical_jn(ell, r, derivative)
    s = c*(j+1j*spherical_yn(ell, r, derivative))
    return ell, (2*ell+1)*1j**ell, j, s


def field(z, rho, height, cutoff):
    r = np.hypot(rho, height)
    ell, weights, _, s = modes(z, r, cutoff)
    return np.exp(1j*height) + (weights*eval_legendre(ell, height/r)) @ s


def determinant(z, r, cutoff):
    n, weights, j, s = modes(z, r, cutoff)
    _, _, dj, ds = modes(z, r, cutoff, True)
    radial = (weights*eval_legendre(n, 0)) @ (dj+ds)
    slope = np.r_[0., n[1:]*eval_legendre(n[1:]-1, 0)]
    axial = (weights*slope) @ (j+s)/r
    return (radial.conjugate()*axial).imag


if __name__ == "__main__":
    for z, r in ((.2, .08), (1., .08), (1., .4), (1., .99), (1., 1.8), (1., 5.)):
        exact = determinant(z, r, 36)
        h = 2e-6*min(r, 1.)
        radial = (field(z, r+h, 0., 28)-field(z, r-h, 0., 28))/(2*h)
        axial = (field(z, r, h, 28)-field(z, r, -h, 28))/(2*h)
        numeric = (radial.conjugate()*axial).imag
        print(f"ka={z:.1f}, kr={r:.2f}: meridian determinant {exact:.9g}, "
              f"relative difference {abs(numeric/exact-1):.2e}")
        assert abs(numeric/exact-1) < 1e-5
        if r < z:
            assert exact < 0
    assert determinant(1., 1.8, 36) > 0 > determinant(1., 5., 36)
