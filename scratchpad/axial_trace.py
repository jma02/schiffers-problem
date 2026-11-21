"""Axial hard-sphere field on a nonaxisymmetric test boundary (NumPy/SciPy)."""

import numpy as np
from scipy.special import eval_legendre, spherical_jn, spherical_yn


def sample(angles, cutoff, a=7.0, eps=0.1):
    # At the equator R=a(1+eps*cos(2*phi)), R_theta=0; the azimuthal
    # component of the test normal need not vanish at a single matched point.
    r = a * (1 + eps * np.cos(2 * angles))
    r_phi = -2 * eps * a * np.sin(2 * angles)
    ur = np.zeros_like(r, dtype=complex)
    ut = np.full_like(r, -1j, dtype=complex)  # (1/r)*d_theta of axial plane wave
    for n in range(cutoff + 1):
        c = -spherical_jn(n, a, True) / complex(spherical_jn(n, a, True), spherical_yn(n, a, True))
        weight = (2 * n + 1) * 1j**n * c
        h = spherical_jn(n, r) + 1j * spherical_yn(n, r)
        dh = spherical_jn(n, r, True) + 1j * spherical_yn(n, r, True)
        ur += weight * dh * eval_legendre(n, 0)
        if n:
            ut -= weight * h * n * eval_legendre(n - 1, 0) / r
    norm = np.hypot(1, r_phi / r)
    return np.stack((r, abs(r_phi / r) / norm, abs(ur) / norm, abs((ur.conjugate() * ut).imag)))


if __name__ == "__main__":
    angles = np.pi * np.array([0, 1 / 8, 1 / 5, 1 / 4])
    coarse, fine = sample(angles, 24), sample(angles, 36)
    np.testing.assert_allclose(coarse, fine, atol=1e-10)
    print("Nonaxisymmetric rival at the equator, k=1, a=7")
    print("  phi/pi     r     |nu_phi|     |d_nu u|     meridian rank determinant")
    for phi, (r, nu_phi, trace, rank) in zip(angles, fine.T):
        print(f"  {phi / np.pi:.3f}    {r:.4f}  {nu_phi:.6f}     {trace:.6e}  {rank:.6e}")
    assert fine[1, -1] > .1 and fine[2, -1] < 1e-11
    assert fine[1, 1] > .1 and fine[2, 1] > .01 and fine[3, 1] > .01
