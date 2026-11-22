"""Combine hard-shell signed Jacobian debit with moments of the same physical shell."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

from soft_singular_library_test import j, y


def derivative(bessel, m, x):
    return (bessel(m - 1, x) - bessel(m + 1, x)) / 2


def discretize(a, b, radial_nodes, angular_nodes, order=36, spatial=True):
    modes = np.arange(order + 1)
    multiplicity = np.where(modes == 0, 1, 2)
    factors = multiplicity * 1j**modes
    ratio = np.array([
        derivative(j, m, a) / complex(derivative(j, m, a), derivative(y, m, a)) for m in modes
    ])
    theta = (np.arange(angular_nodes) + 0.5) * np.pi / angular_nodes
    angle = modes[:, None] * theta
    co, si = np.cos(angle), np.sin(angle)
    far = (-multiplicity * np.sqrt(2 / np.pi) * np.exp(-1j * np.pi / 4) * ratio) @ co
    four_flux = 8 * np.pi * np.mean(abs(far * np.sin(theta))**2)
    nodes, gauss_weights = np.polynomial.legendre.leggauss(radial_nodes)
    weights, baseline, rows = [], [], []
    for node, weight in zip(nodes, gauss_weights):
        r = (a + b + node * (a - b)) / 2
        raw = np.array([j(m, r) for m in modes])
        singular = np.array([y(m, r) for m in modes])
        first = np.array([derivative(j, m, r) for m in modes])
        first_y = np.array([derivative(y, m, r) for m in modes])
        value = factors * (raw - ratio * (raw + 1j * singular))
        radial = factors * (first - ratio * (first + 1j * first_y))
        tangent = -modes * value / r
        htt = radial / r - modes**2 * value / r**2
        hrr = -value - htt
        hrt = -modes * (radial / r - value / r**2)
        u, ur, ut = value @ co, radial @ co, tangent @ si
        rr, rt, tt = hrr @ co, hrt @ si, htt @ co
        z = -(ur.conj() * ut).imag
        laplacian = -2*z - 2*(rr.conj()*rt + rt.conj()*tt).imag
        g = [u.real, u.imag, ur.real**2 + ut.real**2 - u.real**2,
             ur.real*ur.imag + ut.real*ut.imag - u.real*u.imag,
             ur.imag**2 + ut.imag**2 - u.imag**2]
        if spatial:
            tests = [np.cos(theta)*ur - np.sin(theta)*ut - r*np.cos(theta)*u,
                     2*r*ur - r*r*u,
                     2*r*(np.cos(2*theta)*ur - np.sin(2*theta)*ut)
                     - r*r*np.cos(2*theta)*u]
            for test in tests:
                g.extend([test.real, test.imag])
        rows.append(np.stack(g, axis=1))
        baseline.append(-np.sign(z)*laplacian)
        weights.append(np.full(angular_nodes, np.pi*(a-b)*weight*r/angular_nodes))
    return np.concatenate(weights), np.concatenate(baseline), np.concatenate(rows), four_flux


def optimize(weights, baseline, moments, sweeps=24):
    # Rotate/normalize the basis using the Gram matrix, then exactly minimize
    # the weighted piecewise-linear hinge loss on one coordinate at a time.
    eigenvalues, vectors = np.linalg.eigh((moments.T * weights) @ moments)
    basis = vectors[:, eigenvalues > 1e-11 * eigenvalues.max()]
    rotated = moments @ basis
    c = np.zeros(rotated.shape[1])
    residual = baseline.copy()
    for _ in range(sweeps):
        for i, column in enumerate(rotated.T):
            active = np.abs(column) > 1e-13 * np.max(np.abs(column))
            g, w = column[active], weights[active]
            levels = -residual[active] / g
            ordering = np.argsort(levels)
            jumps = (w * np.abs(g))[ordering]
            target = -np.sum(w[g < 0] * g[g < 0])
            index = min(len(levels) - 1, np.searchsorted(np.cumsum(jumps), target))
            step = levels[ordering[index]]
            c[i] += step
            residual += step * column
    return basis @ c


def run(a, b, spatial=True):
    weights, baseline, moments, flux = discretize(a, b, 36, 200, spatial=spatial)
    coefficients = optimize(weights, baseline, moments)
    weights, baseline, moments, flux = discretize(a, b, 72, 512, spatial=spatial)
    before = np.dot(weights, np.maximum(baseline, 0)) / flux
    after = np.dot(weights, np.maximum(baseline + moments @ coefficients, 0)) / flux
    return before, after, coefficients


if __name__ == "__main__":
    for outer, inner in [(2, 1.25), (2, 1), (4, 3.25), (4, 3), (4, 2.5), (8, 6.5), (8, 6)]:
        old, new, coefficients = run(outer, inner)
        print(f"a={outer:g} b={inner:g}   single-density={old:.6f}   joint={new:.6f}")
