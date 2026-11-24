"""Soft disk and doublet controls; k=1, angular measure dtheta/(2*pi)."""

import numpy as np
from scipy.optimize import brentq, root
from scipy.special import hankel1, hankel2, j0, jn_zeros, jv, jvp, yv
from scipy.spatial.distance import cdist


def disk_check():
    a, center, alpha = 1.2, 4.3, 0.37
    n = np.arange(31)
    multiplicities = 2 - (n == 0)
    t = -2 * jv(n, a) / hankel1(n, a)
    c = -0.3 + 0.7j
    g = c * t / 2
    optical = sum(multiplicities * abs(g)**2) + (c.conjugate() * sum(multiplicities * g)).real
    assert abs(optical) < 2e-13

    def scattered(z):
        rel = z - center
        weights = np.exp(1j * center * np.cos(alpha)) * multiplicities * 1j**n * t / 2
        angles = n[:, None] * (np.angle(rel) - alpha)
        return weights @ (hankel1(n[:, None], abs(rel)) * np.cos(angles))

    circle = np.exp(2j * np.pi * np.arange(512) / 512)

    def local_incoming(r):
        radii = np.array([r, r + 0.3])
        means = np.array([scattered(s * circle).mean() for s in radii])
        return np.linalg.solve(np.column_stack((hankel1(0, radii), hankel2(0, radii))), means)[1]

    inner, outer = local_incoming(1.), local_incoming(6.)
    assert abs(inner - scattered(np.array([0j]))[0] / 2) < 5e-13
    assert abs(inner) > 0.05 and abs(outer) < 1e-12
    print(f"physical soft disk: optical defect={optical:.2e}, apparent scattered incoming "
          f"inside={abs(inner):.6f}, outside={abs(outer):.2e}")


class PinnedPocket:
    def __init__(self):
        self.eps = 0.06
        self.q = jn_zeros(1, 1)[0]
        b, m, pairs, spacing = 5.8, 64, 640, 512
        angles = 2 * np.pi * np.arange(m) / m
        remote = 2 * np.pi * spacing * np.arange(1, pairs + 1) + np.pi / 2
        self.centers = np.r_[b * np.exp(1j * angles), remote, -remote]
        self.weights = np.zeros((len(self.centers), 3))
        for col, l in enumerate((1, 3)):
            self.weights[:m, col] = np.cos(l * angles) / (m * jv(l, b))
        self.weights[m:m+pairs, 2] = 1 / pairs
        self.weights[m+pairs:, 2] = -1 / pairs
        xy = np.stack((self.centers.real, self.centers.imag), axis=-1)
        self.gram = self.weights.T @ j0(cdist(xy, xy)) @ self.weights
        self.forward = np.exp(-1j * self.centers.real) @ self.weights

        # Graf addition in the chamber. Reflections leave only odd cosine orders.
        self.n = np.arange(1, 36, 2)
        orders = self.n[:, None]
        self.modes = 2 * (jv(orders, abs(self.centers)) * np.cos(orders * np.angle(self.centers))) @ self.weights
        self.standing = 2 * self.eps * (-1.)**((self.n - 1) // 2)

    def radius(self, params, theta):
        coeff = self.standing + self.modes @ np.r_[1., params]
        angles = coeff[:, None] * np.cos(self.n[:, None] * theta) / np.cos(theta)
        r = np.full(theta.shape, self.q)
        for _ in range(7):
            value = np.sum(angles * jv(self.n[:, None], r), axis=0)
            dr = value / np.sum(angles * jvp(self.n[:, None], r), axis=0)
            r -= dr
            if np.max(abs(dr)) < 2e-13:
                break
        assert np.max(abs(dr)) < 1e-11 and np.max(abs(r - self.q)) < 0.25
        return r

    def companion(self, r, theta, count):
        n = np.arange(3, 2 * count, 2)[:, None]
        high = (np.sin(n * theta) * jv(n, r) / jv(n, self.q)).T
        first = jv(1, r) * np.sin(theta)
        return first, np.column_stack((np.sin(theta), high))

    def solve(self, count):
        theta = (np.arange(3 * count) + 0.5) * np.pi / (6 * count)

        def defects(params, amplitudes=False):
            r = self.radius(params, theta)
            first, modes = self.companion(r, theta, count)
            # The extra sin(theta) column measures the unmet first-order boundary trace.
            coeff = np.linalg.lstsq(modes, -first, rcond=None)[0]
            weight = np.r_[1., params]
            optical = weight @ self.gram @ weight + (1j * self.eps * (self.forward @ weight)).real
            return coeff if amplitudes else np.array([coeff[0], optical])

        sol = root(defects, [2*self.eps, -4.], tol=1e-11)
        assert sol.success and max(abs(defects(sol.x))) < 2e-11
        coeff = defects(sol.x, amplitudes=True)
        fine = (np.arange(193) + 0.31) * np.pi / (2 * 193)
        r = self.radius(sol.x, fine)
        first, modes = self.companion(r, fine, count)
        error = max(abs(first + modes[:, 1:] @ coeff[1:]))

        sites = r[::19] * np.exp(1j * fine[::19])
        weights = self.weights @ np.r_[1., sol.x]
        real_field = self.eps * np.sin(sites.real) + j0(abs(sites[:, None] - self.centers)) @ weights
        assert max(abs(real_field)) < 5e-10 and np.ptp(r) > 1e-3
        # Directly evaluate the outgoing completion at an axis mark (any axis height works).
        y = self.radius(sol.x, np.array([np.pi / 2 - 1e-6]))[0]
        residual = abs(-1j * self.eps + hankel1(0, abs(1j*y - self.centers)) @ weights)
        assert abs(residual - self.eps) < 2e-10
        print(f"companion basis {count}: eta={sol.x[0]:.9f}, beta={sol.x[1]:.9f}, "
              f"held-out trace={error:.2e}, optical={defects(sol.x)[1]:.2e}, "
              f"wall radius range={np.ptp(r):.5f}, missing quadrature={residual:.6f}")
        return sol.x, error


def asymmetric_velocity():
    # The saddle and spectral corrections start at o(tau). Check the leading
    # imaginary wall defect with direct point sources, not a continued modal fit.
    q, b, m = jn_zeros(1, 1)[0], 5.8, 96
    angle = 2 * np.pi * np.arange(m) / m
    centers = b * np.exp(1j * angle)
    base = np.cos(angle) / (m * jv(1, b))
    perturbation = np.zeros(m)
    expected = 0.
    for n, co, si in ((2, 0.5, 0.5), (3, 0.5, 0.), (4, 0.5, 0.5), (5, 1., 0.), (7, 0.5, 0.)):
        weights = (co * np.cos(n * angle) + si * np.sin(n * angle)) / (m * jv(n, b))
        perturbation -= weights * jvp(1, q) / jv(n, q)
        expected += jvp(1, q) * (yv(1, b) / jv(1, b) - yv(n, b) / jv(n, b)) * co

    errors = []
    for tau in (0.01, 0.0025, 0.000625):
        weights = base + tau * perturbation
        r = brentq(lambda s: j0(abs(s - centers)) @ weights, q - 0.2, q + 0.2)
        slope = yv(0, abs(r - centers)) @ weights / tau
        errors.append(abs(slope - expected))
        print(f"asymmetric ring tau={tau:g}: imaginary wall slope={slope:.6f}, "
              f"prediction={expected:.6f}")
    assert abs(expected) > 1 and errors[-1] < 0.01 and errors[-1] < errors[0] / 10


if __name__ == "__main__":
    disk_check()
    pocket = PinnedPocket()
    coarse, _ = pocket.solve(7)
    fine, trace_error = pocket.solve(12)
    assert max(abs(coarse - fine)) < 1e-6 and trace_error < 1e-8
    asymmetric_velocity()
