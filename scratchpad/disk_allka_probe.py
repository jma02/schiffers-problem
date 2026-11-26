"""Floating-point probe: can the hard-disk one-wave proof run at every ka?

Not a certificate.  For a hard disk of radius z (k=1), incidence along theta=0:
 (i)   exterior Neumann arcs.  A rival's exposed wall must have
       nu . grad Re u = nu . grad Im u = 0, so it lies in Z_H = {H = 0},
       H = Im(conj(u_r) u_theta)/r, and is tangent there to the common gradient
       direction e.  On Z_H we report q = |e . grad H| / |grad H| (q == 0 along an
       arc <=> Neumann arc).  The axis theta = 0, pi is a Neumann arc by symmetry.
 (ii)  inner perpendicular segment: sign of the meridian determinant of the
       continued field on 0 < r < z, theta = pi/2.
 (iii) circle: min over 0<theta<pi of |d_theta u(z,theta)| / sin(theta).
Run: python3 -I scratchpad/disk_allka_probe.py
"""
import numpy as np
from scipy.special import jv, yv, jvp, yvp, hankel1, h1vp


def coeffs(z, N):
    n = np.arange(N + 1)
    eps = np.where(n == 0, 1.0, 2.0)
    a = -jvp(n, z) / h1vp(n, z)
    b = 1j * (2 / (np.pi * z)) / h1vp(n, z)
    return n, eps, a, b


def exterior(z, R, nr, nt, N):
    n, eps, a, _ = coeffs(z, N)
    r = np.linspace(z * 1.0005, R, nr)
    t = np.linspace(1e-3, np.pi - 1e-3, nt)
    c = (eps * 1j ** n)[:, None]
    J, Jp = jv(n[:, None], r), jvp(n[:, None], r)
    Hh, Hp = hankel1(n[:, None], r), h1vp(n[:, None], r)
    rad = c * (J + a[:, None] * Hh)          # n x r
    radp = c * (Jp + a[:, None] * Hp)
    cos, sin = np.cos(np.outer(n, t)), np.sin(np.outer(n, t))
    u = rad.T @ cos
    ur = radp.T @ cos
    ut = rad.T @ (-n[:, None] * sin)
    H = np.imag(np.conj(ur) * ut) / r[:, None]
    return r, t, u, ur, ut, H


def neumann_arc_scan(z, R=None, nr=900, nt=900, N=None):
    R = R or z + 25
    N = N or int(z + 40 + R)
    r, t, u, ur, ut, H = exterior(z, R, nr, nt, N)
    dr, dt = r[1] - r[0], t[1] - t[0]
    Hr = np.gradient(H, dr, axis=0)
    Ht = np.gradient(H, dt, axis=1) / r[:, None]
    # common gradient direction e (polar components), from Re u or Im u
    gre = np.stack([ur.real, (ut / r[:, None]).real])
    gim = np.stack([ur.imag, (ut / r[:, None]).imag])
    use_re = np.hypot(*gre) >= np.hypot(*gim)
    e = np.where(use_re, gre, gim)
    e = e / np.maximum(np.hypot(*e), 1e-300)
    gH = np.stack([Hr, Ht])
    q = np.abs((e * gH).sum(0)) / np.maximum(np.hypot(*gH), 1e-300)
    # zero crossings of H between neighbours in r and in theta
    sc = np.zeros_like(H, bool)
    sc[:-1] |= np.sign(H[:-1]) != np.sign(H[1:])
    sc[:, :-1] |= np.sign(H[:, :-1]) != np.sign(H[:, 1:])
    pts_q = q[sc]
    pts_r = np.broadcast_to(r[:, None], H.shape)[sc]
    pts_t = np.broadcast_to(t[None, :], H.shape)[sc]
    return pts_r, pts_t, pts_q


def inner_det(z, N=None, nr=3000):
    N = N or int(2 * z + 30)
    n, eps, _, b = coeffs(z, N)
    r = z * np.linspace(0.02, 0.999, nr)
    w = (np.pi * z / 2) * (yvp(n, z)[:, None] * jv(n[:, None], r) - jvp(n, z)[:, None] * yv(n[:, None], r))
    wp = (np.pi * z / 2) * (yvp(n, z)[:, None] * jvp(n[:, None], r) - jvp(n, z)[:, None] * yvp(n[:, None], r))
    c = (eps * 1j ** n * b)[:, None]
    th = np.pi / 2
    ur = (c * wp * np.cos(n * th)[:, None]).sum(0)
    ut = (c * w * (-n * np.sin(n * th))[:, None]).sum(0)
    u = (c * w * np.cos(n * th)[:, None]).sum(0)
    det = np.imag(np.conj(ur) * ut) / r
    return r, det, u


def circle_slope(z, N=None, nt=20000):
    N = N or int(z + 40)
    n, eps, _, b = coeffs(z, N)
    t = np.linspace(1e-4, np.pi - 1e-4, nt)
    du = ((eps * 1j ** n * b)[:, None] * (-n[:, None] * np.sin(np.outer(n, t)))).sum(0)
    return t, np.abs(du) / np.sin(t)


if __name__ == "__main__":
    print(" ka | Z_H pts off axis | min q off axis (where) | inner det sign changes | min |d_th u|/sin")
    for z in [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.5, 8.0, 10.0]:
        pr, pt, pq = neumann_arc_scan(z)
        off = (pt > 0.02) & (pt < np.pi - 0.02)
        if off.any():
            i = np.argmin(pq[off])
            mq = f"{pq[off][i]:.3e} (r={pr[off][i]:.2f}, th={pt[off][i]:.2f})"
            nsmall = int((pq[off] < 1e-2).sum())
        else:
            mq, nsmall = "none", 0
        r, det, u = inner_det(z)
        sgn = np.sign(det)
        changes = int((sgn[1:] != sgn[:-1]).sum())
        t, s = circle_slope(z)
        print(f"{z:4.1f} | {int(off.sum()):6d} ({nsmall} with q<0.01) | {mq} | "
              f"{changes} (det at r=0.02z: {det[0]:+.2e}) | {s.min():.4f} at th={t[s.argmin()]:.3f}")
