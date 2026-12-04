"""Exploratory, non-interval phase-winding scan outside round soft and hard disks.

Requires NumPy and the Windows UCRT integer-order cylindrical Bessel routines.
Run with the dimensionless disk radii to be investigated as positional arguments.
"""
import ctypes
import math
import sys
import numpy as np


lib = ctypes.CDLL("ucrtbase.dll")
jn, yn = lib._jn, lib._yn
for function in (jn, yn):
    function.argtypes = [ctypes.c_int, ctypes.c_double]
    function.restype = ctypes.c_double


def hankel(n, x):
    return complex(jn(n, x), yn(n, x))


def scan(t):
    nmax = math.ceil(t + 12 * t**(1/3) + 20)
    ns = np.arange(nmax + 1)
    theta = np.linspace(0, np.pi, max(400, math.ceil(32*t)) + 1)
    x = t + np.arange(0.02, max(30, 2*t) + 0.02, 0.07)
    cos = np.cos(ns[:, None] * theta)
    base = np.array([hankel(n, t) for n in range(nmax + 2)])
    d_base = np.r_[-base[1], (base[:-2] - base[2:]) / 2]
    # Upward H recurrence on r>=t is numerically benign for this diagnostic.
    # Its regular J part at t uses the CRT directly (not the unstable upward J recurrence).
    h = np.zeros((len(x), nmax+1), dtype=complex)
    for n in (0, 1):
        h[:, n] = [hankel(n, float(xx)) for xx in x]
    for n in range(1, nmax):
        h[:, n+1] = (2*n/x)*h[:, n] - h[:, n-1]
    for label, values in (("soft", base[:-1]), ("hard", d_base)):
        coeff = -(1 + (ns != 0))*(1j**ns)*values.real/values
        U = np.exp(1j*x[:, None]*np.cos(theta)) + (h*coeff) @ cos
        phase_x = np.angle(U[1:, :]*U[:-1, :].conj())
        phase_y = np.angle(U[:, 1:]*U[:, :-1].conj())
        index = (phase_x[:, :-1]+phase_y[1:, :]-phase_x[:, 1:]-phase_y[:-1, :])/(2*np.pi)
        ii, jj = np.nonzero(np.abs(index) > .5)
        margin = np.abs(U)/(np.minimum(1., x-t)[:,None] if label == "soft" else 1.)
        near = np.unravel_index(np.argmin(margin), margin.shape)
        print(t, label, "unit-index cells", len(ii), "min scaled modulus",
              round(margin[near], 9), "at", round(x[near[0]], 4), round(theta[near[1]], 5),
              "first cells", [(round(x[i], 3), round(theta[j], 5), int(round(index[i,j])))
                              for i,j in zip(ii[:4],jj[:4])], flush=True)


if __name__ == "__main__":
    for value in map(float, sys.argv[1:] or [2, 4, 8, 12, 16, 24, 32]):
        scan(value)
