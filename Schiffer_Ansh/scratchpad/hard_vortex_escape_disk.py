"""Deterministic disk multipole experiment for paths excluding additional hard walls."""

import argparse
import ctypes
import ctypes.util
import os
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def bessel(name):
    lib = ctypes.CDLL("msvcrt" if sys.platform == "win32" else ctypes.util.find_library("m"))
    f = getattr(lib, ("_" if sys.platform == "win32" else "") + name)
    f.argtypes = [ctypes.c_int, ctypes.c_double]
    f.restype = ctypes.c_double
    return f


J, Y = bessel("jn"), bessel("yn")


def H(n, z):
    return J(n, z) + 1j * Y(n, z)


def fields(k, r, theta):
    ell = np.arange(int(k + 24))
    a = np.array(
        [
            -(1 if n == 0 else 2) * 1j**int(n)
            * (J(n-1, k) - J(n+1, k)) / (H(n-1, k) - H(n+1, k))
            for n in ell
        ]
    )
    rad = np.array([[a[n] * H(n, k*s) for n in ell] for s in r])
    drad = np.array([[a[n]*k*(H(n-1, k*s)-H(n+1, k*s))/2 for n in ell] for s in r])
    ct = np.cos(ell[:, None] * theta)
    st = np.sin(ell[:, None] * theta)
    incident = np.exp(1j*k*r[:, None]*np.cos(theta))
    u = incident + rad @ ct
    ur = 1j*k*np.cos(theta)*incident + drad @ ct
    ua = -1j*k*np.sin(theta)*incident - (rad*ell[None, :]) @ st / r[:, None]
    return u, ur, ua


def survey(k, nr, nt):
    r = np.linspace(1, 1 + 10/k, nr)
    theta = np.linspace(0, np.pi, nt)
    u, ur, ua = fields(k, r, theta)
    radial = np.angle(u[1:, :] * u[:-1, :].conj())
    angle = np.angle(u[:, 1:] * u[:, :-1].conj())
    winding = np.rint((radial[:, :-1] + angle[1:] - radial[:, 1:] - angle[:-1])/(2*np.pi))
    det = np.imag(ur.conj()*ua)
    for i, j in zip(*np.nonzero(winding)):
        rr, th = r[i:i+2].mean(), theta[j:j+2].mean()
        for _ in range(5):
            v, vr, va = (x.item() for x in fields(k, np.array([rr]), np.array([th])))
            jac = np.array([[vr.real, rr*va.real], [vr.imag, rr*va.imag]])
            dr, da = np.linalg.solve(jac, [v.real, v.imag])
            rr, th = rr-dr, th-da
        stream = int(np.sign(winding[i,j]))
        rtest = 1 + (rr-1)*np.linspace(1e-4, 1, 220)
        _, vr, va = fields(k, rtest, np.array([th]))
        radial_w = stream*np.imag(vr.conj()*va).ravel()/(rtest-1)
        print(f"  degree {stream:+d}, r {rr:.7f}, angle {np.degrees(th):.4f}, "
              f"signed det/(r-1) in [{min(radial_w):.5g}, {max(radial_w):.5g}]")
    print(f"k={k:g}, upper zeros {np.count_nonzero(winding)}, "
          f"min_grid |U|={abs(u).min():.4g}, max_grid |W|={abs(det).max():.4g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("ka", type=float, nargs="+")
    parser.add_argument("--nr", type=int, default=241)
    parser.add_argument("--nt", type=int, default=441)
    args = parser.parse_args()
    for k in args.ka:
        survey(k, args.nr, args.nt)
