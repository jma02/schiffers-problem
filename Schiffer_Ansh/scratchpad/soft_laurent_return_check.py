"""Numerical one-wave continuation through a folded sheet of a nonseparable oval."""

import ctypes
import ctypes.util
import os
import sys
from collections import deque

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def bessel_real(name, x):
    lib = ctypes.CDLL("msvcrt" if sys.platform == "win32" else ctypes.util.find_library("m"))
    method = getattr(lib, ("_" if sys.platform == "win32" else "") + name)
    method.argtypes = [ctypes.c_double]
    method.restype = ctypes.c_double
    return np.fromiter(map(method, x.ravel()), float, count=x.size).reshape(x.shape)


class Oval:
    def __init__(self):
        self.b = 0.46
        self.a = 0.015 * np.exp(1j * np.sqrt(2))
        self.k = 6
        self.d = np.exp(0.41j)

    def f(self, t):
        return t + self.a / t + self.b / t**2

    def fp(self, t):
        return 1 - self.a / t**2 - 2 * self.b / t**3

    def trace(self, count, verify_flux=False):
        theta = 2 * np.pi * np.arange(count) / count
        t = np.exp(1j * theta)
        points = self.f(t)
        sep = np.abs(points[:, None] - points[None, :])
        diag = np.diag_indices(count)
        sep[diag] = 1
        j0 = bessel_real("j0", self.k * sep)
        y0 = bessel_real("y0", self.k * sep)
        j0[diag] = 1
        sine_sq = 4 * np.sin((theta[:, None] - theta[None, :]) / 2)**2
        sine_sq[diag] = 1
        regular = (1j * j0 - y0) / 4 + j0 * np.log(sine_sq) / (4 * np.pi)
        regular[diag] = 0.25j - (np.log(self.k * abs(self.fp(t)) / 2) + np.euler_gamma) / (2 * np.pi)
        freq = np.abs(np.fft.fftfreq(count, d=1/count))
        freq[0] = 1
        coeff = -2 * np.pi / freq
        coeff[0] = 0
        log_weights = np.fft.ifft(coeff).real
        off = (np.arange(count)[:, None] - np.arange(count)[None, :]) % count
        single = (2 * np.pi / count) * regular - j0 * log_weights[off] / (4 * np.pi)
        incident = np.exp(1j * self.k * np.real(np.conj(self.d) * points))
        density = np.linalg.solve(single, incident)
        if verify_flux:
            normal_scale = t * self.fp(t)
            direction_cosine = np.real((points[:, None] - points[None, :])
                                       * normal_scale[:, None].conj()) / sep
            h1 = bessel_real("j1", self.k * sep) + 1j*bessel_real("y1", self.k * sep)
            adjoint = -0.25j * self.k * h1 * direction_cosine
            boundary_second = -t - self.a / t - 4*self.b / t**2
            adjoint[diag] = np.real(boundary_second * normal_scale.conj()) / (4*np.pi*abs(normal_scale)**2)
            incident_derivative = 1j * self.k * np.real(self.d.conj() * normal_scale) * incident
            residual = 0.5*density + (2*np.pi/count)*(adjoint @ density) - incident_derivative
            print("independent conormal-equation residual", count, np.max(abs(residual)))
        return np.fft.fft(density) / count

    def quotient(self, coeff, degrees, s, theta):
        nodes, weights = np.polynomial.legendre.leggauss(28)
        u = s * nodes
        t = np.exp(s + 1j * theta)
        arg = np.exp(u + 1j * theta)
        prod = (self.f(t) - self.f(arg)) * np.conj(self.f(t) - self.f(np.exp(-u + 1j * theta)))
        scale = -self.k**2 * prod / 4
        value, term = np.ones_like(scale), np.ones_like(scale)
        for j in range(1, 20):
            term = term * scale / j**2
            value += term
        analytic_trace = np.exp((u[:, None] + 1j * theta) * degrees) @ coeff
        return np.dot(weights, value * analytic_trace) / 2


def exterior_mesh(oval, trunc_count, radial, angular, threshold):
    coeff = oval.trace(trunc_count)
    density = np.fft.ifft(coeff * trunc_count)
    src = oval.f(np.exp(2j * np.pi * np.arange(trunc_count) / trunc_count))
    source_l1 = 2 * np.pi * np.mean(abs(density))
    start, stop = 0.025, np.log(10)
    levels = np.linspace(start, stop, radial + 1)
    angles = 2 * np.pi * np.arange(angular) / angular
    grid = np.exp(levels[:, None] + 1j * angles)
    x = oval.f(grid)
    total = np.exp(1j * oval.k * np.real(np.conj(oval.d) * x))
    # Cubic Hermite interpolation of the fundamental kernel away from its pole.
    step = 0.002
    ht = np.arange(1, 38000) * step
    hv = bessel_real("j0", ht) + 1j * bessel_real("y0", ht)
    hs = -step * (bessel_real("j1", ht) + 1j * bessel_real("y1", ht))
    increments = np.empty(x.size, dtype=complex)
    for first in range(0, x.size, 128):
        chunk = x.ravel()[first:first+128]
        args = oval.k * abs(chunk[:, None] - src[None, :])
        real_index = args / step - 1
        i = np.maximum(np.floor(real_index).astype(int), 0)
        u = real_index - i
        v = 1 - u
        hankel = (v*v*(1+2*u)*hv[i] + u*u*(1+2*v)*hv[i+1]
                  + u*v*v*hs[i] - u*u*v*hs[i+1])
        close = args < 0.1
        if np.any(close):
            hankel[close] = bessel_real("j0", args[close]) + 1j*bessel_real("y0", args[close])
        increments[first:first+len(chunk)] = (0.25j * 2*np.pi/trunc_count) * (hankel @ density)
    total -= increments.reshape(total.shape)
    pos = abs(total) > threshold
    adjacent = pos & np.roll(pos, -1, axis=1)
    eligible = adjacent[1:] & adjacent[:-1]
    reached = np.zeros_like(eligible)
    queue = deque((radial-1, j) for j in range(angular) if eligible[-1, j])
    while queue:
        i, j = queue.popleft()
        if reached[i, j]:
            continue
        reached[i, j] = True
        for m, n in ((i-1, j), (i+1, j), (i, (j-1) % angular), (i, (j+1) % angular)):
            if 0 <= m < radial and eligible[m, n] and not reached[m, n]:
                queue.append((m, n))
    mid = np.exp(0.5*(levels[1:,None]+levels[:-1,None]) + 1j*(angles+np.pi/angular))
    area = abs(mid * oval.fp(mid))**2 * (levels[1]-levels[0]) * 2*np.pi/angular
    thin_strip = np.pi*(np.expm1(2*start) - abs(oval.a)**2*np.expm1(-2*start)
                        - 2*abs(oval.b)**2*np.expm1(-4*start))
    print("exterior mesh", radial, angular, threshold, "omitted area", thin_strip + area[~reached].sum(),
          "inner strip", thin_strip, "trace L1", source_l1)


def run():
    oval = Oval()
    theta = 0.055
    inner_s = -0.14
    t = np.exp(inner_s + 1j * theta)
    roots = np.roots([1, -oval.f(t), oval.a, oval.b])
    outer = [r for r in roots if abs(r) > 1]
    assert len(outer) == 1
    outer_s, outer_theta = np.log(abs(outer[0])), np.angle(outer[0])
    print("native endpoint log radius/angle", outer_s, outer_theta)
    for count in (256, 512, 1024):
        co = oval.trace(count, verify_flux=True)
        for cut in (24, 32, 40, 48, 56):
            modes = np.arange(-cut, cut + 1)
            coeff = co[modes]
            vals = np.array([oval.quotient(coeff, modes, s, theta) for s in np.linspace(inner_s, 0, 80)])
            native = outer_s * oval.quotient(coeff, modes, outer_s, outer_theta)
            paired_difference = inner_s * vals[0] - native
            print(count, cut, "%.9g" % np.min(abs(vals)), "%.9g" % abs(paired_difference),
                  "%.9g" % max(abs(coeff[0]), abs(coeff[-1])))
    if "--exterior" in sys.argv:
        for radial, angular in ((100, 240), (160, 360)):
            exterior_mesh(oval, 512, radial, angular, 0.035)


if __name__ == "__main__":
    run()
