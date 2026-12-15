"""Finite tests for empty-angle-around-an-incoming-wave.md.

Requires NumPy and mpmath. These are numerical checks, not interval bounds.
"""
import math
import mpmath as mp
import numpy as np


def contour():
    # In |u| <= 14/sqrt(r) the contour is straight at the tested radii.
    nodes, weights = np.polynomial.legendre.leggauss(240)
    largest = 0.
    for r in (1024, 4096, 16384):
        t = (1+1j)*14*nodes/math.sqrt(r)
        factor = (1+1j)*14/math.sqrt(r)/(np.pi*1j)
        assert np.abs(t.real).max() < np.pi/4
        kernel = np.exp(1j*r*np.cosh(t))
        for m in (0, 1, 20, math.isqrt(r), 2*math.isqrt(r)):
            numerical = factor*np.dot(weights, kernel*np.cosh(m*t))
            exact = (1j)**m*complex(mp.hankel1(m, r))
            largest = max(largest, abs(numerical/exact-1))
    assert largest < 1.e-9
    print(f"Max relative error in 15 contour comparisons: {largest:.3g}")


def angular(n, width):
    r = n*n
    l = int(.15*n)
    q = n-l
    delta = width/n
    assert delta <= 1
    grid = 2*np.pi*np.arange(8*n)/(8*n)
    den = np.cos(.85*delta/2)
    filt = np.ones_like(grid)
    filt[1:] = (np.sin((l+1)*grid[1:]/2)/((l+1)*np.sin(grid[1:]/2)))**2
    cheb = np.zeros(2*q+1)
    cheb[2*q] = 1
    norm = np.polynomial.chebyshev.chebval(1/den, cheb)
    polynomial = filt*np.polynomial.chebyshev.chebval(np.cos(grid/2)/den, cheb)/norm
    m = np.arange(-n, n+1)
    p = np.fft.ifft(polynomial)[m]
    assert abs(p.sum()-1) < 1.e-10
    assert np.max(np.abs(p)) <= 1/(l+1)+1.e-10
    # Hankel recurrence with independently evaluated initial values.
    H = np.zeros(n+1, dtype=complex)
    H[0], H[1] = complex(mp.hankel1(0, r)), complex(mp.hankel1(1, r))
    for j in range(1, n):
        H[j+1] = 2*j/r*H[j]-H[j-1]
    assert abs(H[n]/complex(mp.hankel1(n, r))-1) < 1.e-10
    angles = np.linspace(delta, np.pi, 1024)
    signed = np.r_[-angles, angles]
    E = np.exp(-1j*np.outer(signed, m))
    flat = np.abs(E @ p)
    radiated = np.abs(E @ (p*(1j)**np.abs(m)*H[np.abs(m)]))*math.sqrt(np.pi*r/2)
    assert np.max(flat) <= 1/norm + 1.e-10
    assert np.max(np.abs(radiated[:1024]-radiated[1024:])) < 1.e-10
    assert np.max(radiated) < .01
    print(f"n={n:3d}, n*delta={width:2d}, sampled exterior maxima: "
          f"polynomial {flat.max():.5g}, outgoing {radiated.max():.5g}")


if __name__ == "__main__":
    contour()
    for n in (32, 64, 128):
        for width in (10, 18):
            angular(n, width)
