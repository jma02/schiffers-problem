"""False soft walls under truncation and separately satisfied hard constraints."""

import numpy as np
from scipy.special import eval_legendre, roots_legendre, spherical_jn


def soft_truncation(z, cutoff):
    x, w = roots_legendre(100)
    n = np.arange(cutoff+1)
    cancelled = ((2*n+1)*1j**n*spherical_jn(n, z)) @ eval_legendre(n[:, None], x)
    measured = np.sqrt(w @ abs(np.exp(1j*z*x)-cancelled)**2/2)
    higher = np.arange(cutoff+1, cutoff+40)
    expected = np.sqrt((2*higher+1) @ spherical_jn(higher, z)**2)
    return measured, expected


if __name__ == "__main__":
    for l in (4, 8, 12):
        actual, predicted = soft_truncation(2., l)
        print(f"soft ball, ka=2, stop at l={l:2d}: "
              f"boundary RMS {actual:.9g}, omitted-mode norm {predicted:.9g}")
        assert predicted > 0 and abs(actual-predicted) < 2e-15

    for r in (1., np.pi/2):
        c = -1j*r*r/(1j*r-1)
        back = abs(-1j*np.exp(-1j*r)+c*np.exp(1j*r)*(1j*r-1)/r**2)
        flux = abs(c)**2-c.imag
        print(f"hard monopole, R=S={r:.8f}: opposite-axis mismatch {back:.8g}, "
              f"flux / (4*pi) {flux:.8g}")
        assert (back < 1e-12) == (r > 1.)
        assert (abs(flux) < 1e-12) == (r == 1.)
