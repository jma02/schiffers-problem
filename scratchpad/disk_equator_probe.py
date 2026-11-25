"""Floating-point probe for the 2D hard-disk analogue of hard-sphere-equator.md.

Not a certificate.  For a hard disk of radius z (k=1), incidence along +x2
(theta measured from d), the total field is
    u(r,theta) = sum_n eps_n i^n b_n w_n(r) cos(n theta),
    b_n = i (2/(pi z)) / H_n'(z),
    w_n(r) = (pi z/2) (Y_n'(z) J_n(r) - J_n'(z) Y_n(r))   (real, w_n(z)=1, w_n'(z)=0).
Checks, for each z:
  C_out = sum eps_n |b_n - J_n(z)|  (<1 gives exterior phase lift),
  sign of the meridian determinant Im(conj(u_r) u_theta / r) on the inner
  perpendicular segment theta=pi/2, 0<r<z (want one strict sign),
  sign of d/dtheta Im u on the circle for 0<theta<pi (want one strict sign),
  Re u > 0 on the inner perpendicular segment.
Run: python3 -I scratchpad/disk_equator_probe.py
"""
import numpy as np
from scipy.special import jv, yv, jvp, yvp

NMAX = 40


def coeffs(z):
    n = np.arange(NMAX + 1)
    Hp = jvp(n, z) + 1j * yvp(n, z)
    b = 1j * (2 / (np.pi * z)) / Hp
    eps = np.where(n == 0, 1.0, 2.0)
    return n, b, eps


def w(n, z, r, deriv=0):
    if deriv == 0:
        return (np.pi * z / 2) * (yvp(n, z) * jv(n, r) - jvp(n, z) * yv(n, r))
    return (np.pi * z / 2) * (yvp(n, z) * jvp(n, r) - jvp(n, z) * yvp(n, r))


def check(z, nr=4000, nt=2000):
    n, b, eps = coeffs(z)
    cout = np.sum(eps * np.abs(b - jv(n, z)))
    # inner perpendicular segment theta = pi/2
    r = z * np.linspace(1e-4, 1 - 1e-6, nr)
    c = eps[:, None] * (1j ** n)[:, None] * b[:, None]
    th = np.pi / 2
    W = np.array([w(k, z, r) for k in n])
    Wp = np.array([w(k, z, r, 1) for k in n])
    u = np.sum(c * W * np.cos(n * th)[:, None], axis=0)
    ur = np.sum(c * Wp * np.cos(n * th)[:, None], axis=0)
    ut = np.sum(c * W * (-n * np.sin(n * th))[:, None], axis=0)
    det = np.imag(np.conj(ur) * ut / r)
    # circle
    t = np.linspace(1e-3, np.pi - 1e-3, nt)
    cc = eps * (1j ** n) * b
    dIm = np.imag(np.sum(cc[:, None] * (-n[:, None] * np.sin(np.outer(n, t))), axis=0))
    return cout, det.min(), det.max(), (dIm / np.sin(t)).max(), (dIm / np.sin(t)).min(), u.real.min()


if __name__ == "__main__":
    print(" z     C_out    det_min      det_max      dImu/sin max   min    Re u min")
    for z in [0.05, 0.1, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.2, 2.5]:
        res = check(z)
        print(f"{z:4.2f} " + " ".join(f"{v: .5e}" for v in res))
