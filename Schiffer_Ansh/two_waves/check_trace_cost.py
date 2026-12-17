"""Finite tests for the trace energy estimate, independent of scattering."""
from math import pi, sqrt, log, exp, sin, asin
import numpy as np


def cutoff_check():
    # The same peak-to-base logarithm for different-sized disks.
    p = 34.470972331
    L = 50.
    for M in (10., 36., 100., 256.):
        n = int(M*M)
        factors = 1./np.arange(1, n+1)**2
        factors /= factors.sum()
        ell, delta = exp(-M), exp(-sqrt(M))
        r, s = ell*factors, delta*factors
        slope = 1./np.log(s/r)
        assert abs(np.sum(s)-delta) < 1e-12
        energies = 2*pi*slope**2*(np.log(s)-np.log(r))
        assert np.max(abs(energies-2*pi/(M-sqrt(M)))) < 1e-12
        # Maximal arc cut by an individual disk of radius s.
        removed = 2*p*np.sum(np.arcsin(s/p))
        assert removed <= 3*delta
        lower = (2*pi*p-removed)/(pi*L**2+np.sum(energies))
        assert 0 < n*lower/M < p
    print("Nonuniform cover and common logarithmic energy passed")


def equal_spacing():
    p = 34.470972331
    for m in (12, 30, 60, 144):
        n = m**3
        d, r = 2*pi*p/n, exp(-m)/n
        s = d/8
        assert 2*s < 2*p*sin(pi/n) and s > r
        assert 2*p*sin(3*pi/n) > 2*d
        assert 2*p*asin(s/(2*p)) < d/2
        # The radial log cutoff attains equality in Cauchy-Schwarz
        # at each small circle.
        cost = 2*pi/log(s/r)
        assert abs(d/cost - p*(m+log(pi*p/4))/n) < 1e-13
        t = np.linspace(log(r), log(s), 200)
        u = (t-t[0])/(t[-1]-t[0])
        energy = 2*pi*np.sum(np.diff(u)**2/np.diff(t))
        assert abs(energy-cost) < 1e-12
    print("Equal spacing, leading constant and radial energy passed")


if __name__ == "__main__":
    cutoff_check()
    equal_spacing()
