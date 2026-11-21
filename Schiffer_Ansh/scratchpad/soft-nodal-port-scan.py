"""Numerical screening of the real sign-slab port matrix for a free plane."""
import math
import numpy as np


def bessel_scale(n, t):
    term = total = 1.0
    for j in range(1, 200):
        term *= -t * t / (4 * j * (n + j))
        total += term
        if abs(term) < 1e-18:
            break
    return total


def free_ports(t, phases, npoints=8192, modes=400):
    theta = np.arange(npoints) * (2 * np.pi / npoints)
    coord = t * np.cos(theta)
    model = []
    for phase in phases:
        roots = [phase + (j + 0.5) * np.pi for j in range(-16, 17)
                 if -t < phase + (j + 0.5) * np.pi < t]
        ends = [-t - 1, *roots, t + 1]
        for lo, hi in zip(ends, ends[1:]):
            sel = (coord >= lo) & (coord < hi)
            values = np.where(sel, np.cos(coord - phase), 0.0)
            hat = np.fft.rfft(values)[:modes + 1] / npoints
            model.append((phase, max(lo, -t), min(hi, t), hat))
    eig_dtn = np.array([n - t * t * bessel_scale(n + 1, t)
                        / (2 * (n + 1) * bessel_scale(n, t))
                        for n in range(modes + 1)])
    eig_dtn[1:] *= 2
    M = np.zeros((len(model), len(model)))
    # x=t*sin(theta) removes the square-root endpoint singularity.
    nodes, weights = np.polynomial.legendre.leggauss(40)
    for i, (a, li, ri, fi) in enumerate(model):
        for j, (b, lj, rj, fj) in enumerate(model[:i + 1]):
            lo, hi = max(li, lj), min(ri, rj)
            interior = 0
            if lo < hi:
                L, H = math.asin(lo / t), math.asin(hi / t)
                v = (L + H) / 2 + (H - L) / 2 * nodes
                integrand = -np.cos(2 * t * np.sin(v) - a - b)
                interior = (H - L) / 2 * np.dot(weights, integrand * np.cos(v)**2) * t*t/np.pi
            M[i, j] = M[j, i] = interior - np.real(np.dot(fi.conj(), eig_dtn * fj))
    return np.linalg.eigvalsh(M)


if __name__ == "__main__":
    for t in [3.9, 5.137, 5.3, 5.55, 6.4, 7.05, 8.5, 9.0, 10.0, 12.0]:
        for phases in ([0], [0, math.pi / 2], [0, math.pi / 3, 2 * math.pi / 3]):
            vals = free_ports(t, phases)
            print(t, len(phases), sum(vals < -1e-5),
                  np.array2string(vals[vals < -1e-5], precision=3))
