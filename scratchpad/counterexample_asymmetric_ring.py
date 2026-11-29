"""Search two asymmetric disk-radius defects and incidence against the native wall trace.

Run with OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_asymmetric_ring.py.
Both defects belong to a seven-disk ring; they have opposite signs and lie at
angular positions 0 and 4*pi/7. The illumination wavenumber is fixed.
"""

import numpy as np
from scipy.linalg import solve, svdvals
from scipy.special import hankel1, jv
from scipy.optimize import minimize
from counterexample_ring_doublet import best_radial_trace, vortices, FIRST_DIPOLE

COUNT = 7
K = 8.9427588342
BASE = 0.68 * np.sin(np.pi / COUNT)
CENTERS = np.exp(2j * np.pi * np.arange(COUNT) / COUNT)


class AsymmetricArray:
    def __init__(self, order, center_order):
        self.k = K
        self.m = m = np.arange(-order, order + 1)
        self.q = q = np.arange(-center_order, center_order + 1)
        self.ref = hankel1(m, K * BASE)
        size = len(m) * COUNT
        self.interaction = np.zeros((size, size), complex)
        self.translation = np.empty((len(q), size), complex)
        diff = m[None, :] - m[:, None]
        for j, z in enumerate(CENTERS):
            rows = slice(j * len(m), (j + 1) * len(m))
            for neighbor, c in enumerate(CENTERS):
                if neighbor == j:
                    continue
                dist = z - c
                cols = slice(neighbor * len(m), (neighbor + 1) * len(m))
                h = hankel1(np.arange(-2 * order, 2 * order + 1), K * abs(dist))
                self.interaction[rows, cols] = (
                    h[diff + 2 * order] * np.exp(1j * diff * np.angle(dist)) / self.ref
                )
            order_diff = m[None, :] - q[:, None]
            h = hankel1(np.arange(-order - center_order, order + center_order + 1), K)
            self.translation[:, rows] = (
                h[order_diff + order + center_order]
                * np.exp(1j * order_diff * np.angle(-z))
                / self.ref
            )

    def solve(self, positive, negative, angles):
        a = np.full(COUNT, BASE)
        a[0] *= 1 + positive
        a[2] *= 1 + negative
        self.radii = a
        local_j = jv(self.m, K * a[:, None])
        diagonal = (hankel1(self.m, K * a[:, None]) / self.ref).ravel()
        mat = local_j.ravel()[:, None] * self.interaction + np.diag(diagonal)
        plane = np.exp(1j * K * np.real(CENTERS[:, None] * np.exp(-1j * angles)))
        load = (
            -(1j**self.m)[None, :, None]
            * np.exp(-1j * self.m[:, None] * angles)
            * local_j[:, :, None]
            * plane[:, None, :]
        )
        self.local = solve(mat, load.reshape(-1, len(angles)))
        self.coef = (1j**self.q)[:, None] * np.exp(
            -1j * self.q[:, None] * angles
        ) + self.translation @ self.local
        self.angles = angles
        return self.coef

    def center_coefficients(self, order):
        assert order == self.q[-1]
        return self.coef[:, 0]

    def direct(self, z):
        u = np.exp(1j * K * np.real(z * np.exp(-1j * self.angles[0])))
        w = self.local[:, 0].reshape(COUNT, -1) / self.ref
        for c, coeff in zip(CENTERS, w):
            dz = z - c
            u += (
                hankel1(self.m, K * abs(dz)[:, None])
                * np.exp(1j * np.angle(dz)[:, None] * self.m)
            ) @ coeff
        return u


class Search:
    def __init__(self, order=13, center_order=25, angular=64, radial=65):
        self.array = AsymmetricArray(order, center_order)
        q = self.array.q
        theta = 2 * np.pi * np.arange(angular) / angular
        xs = np.linspace(0.85 * FIRST_DIPOLE, 1.15 * FIRST_DIPOLE, radial)
        modes = np.exp(1j * theta[:, None] * q)
        self.grid = (modes[:, None, :] * jv(q, xs[:, None])[None, :, :]).reshape(
            angular * radial, -1
        )
        self.guard = modes * jv(q, 1.84)
        self.angular = angular
        self.radial = radial

    def score(self, ep, en, angles):
        c = self.array.solve(ep, en, angles)
        guard = self.guard @ c
        energy = np.mean(abs(guard) ** 2, axis=0)
        split = abs(np.mean(guard**2, axis=0))
        scale = np.sqrt(energy)
        rank = np.sqrt(np.maximum(energy - split, 0) / (energy + split))
        u = (self.grid @ c).reshape(self.angular, self.radial, -1)
        left = u[:, :-1, :]
        diff = np.diff(u, axis=1)
        frac = np.clip(
            -np.real(np.conj(diff) * left) / np.maximum(abs(diff) ** 2, 1e-30), 0, 1
        )
        profile = np.min(abs(left + frac * diff), axis=1)
        rms = np.sqrt(np.mean(profile**2, axis=0))
        peak = profile.max(axis=0)
        return np.array([rms, peak, scale, rank, rms / scale])


def main():
    search = Search()
    incidence = 2 * np.pi * (np.arange(64) + 0.37) / 64
    best = None
    evaluated = 0
    accepted = 0
    for ep in [0.015, 0.05, 0.09, 0.13]:
        for en in [-0.02, -0.06, -0.10, -0.14]:
            scores = search.score(ep, en, incidence)
            evaluated += len(incidence)
            valid = (scores[2] >= 3.0) & (scores[3] >= 0.35)
            accepted += sum(valid)
            for pos in np.flatnonzero(valid):
                if best is None or scores[0, pos] < best[0]:
                    best = (scores[0, pos], ep, en, incidence[pos])
    print(
        "scanned/admitted/best (absolute RMS, positive defect, negative defect, angle)",
        evaluated,
        accepted,
        best,
        flush=True,
    )
    _, ep, en, alpha = best

    def metrics(x):
        return search.score(x[0], x[1], np.array([x[2]]))[:, 0]

    def interior_constraints(x):
        values = metrics(x)
        return np.array([values[2] - 3.001, values[3] - 0.3501])

    fit = minimize(
        lambda x: metrics(x)[0],
        [ep, en, alpha],
        bounds=[(0.012, 0.15), (-0.16, -0.012), (alpha - 0.18, alpha + 0.18)],
        constraints={"type": "ineq", "fun": interior_constraints},
        method="SLSQP",
        options={"ftol": 1e-11, "maxiter": 100},
    )
    # Keep the two-quadrature requirement exact for the final choice.
    refined = search.score(fit.x[0], fit.x[1], np.array([fit.x[2]]))[:, 0]
    if refined[2] >= 3 and refined[3] >= 0.35:
        ep, en, alpha = fit.x
    print(
        "polished geometry",
        ep,
        en,
        alpha,
        "optimizer result",
        fit.x,
        refined,
        flush=True,
    )
    for order in [16, 24, 32]:
        arr = AsymmetricArray(order, 48)
        c = arr.solve(ep, en, np.array([alpha]))[:, 0]
        theta = 2 * np.pi * (np.arange(512) + 0.273) / 512
        guard = (np.exp(1j * theta[:, None] * arr.q) * jv(arr.q, 1.84)) @ c
        guard_s = svdvals(np.array([guard.real, guard.imag])) / np.sqrt(len(theta))
        scale = np.linalg.norm(guard_s)
        rad, trace = best_radial_trace(K, c, theta)
        z = rad * np.exp(1j * theta)
        direct = arr.direct(z)
        check = 2 * np.pi * (np.arange(109) + 0.2) / 109
        wall = (CENTERS[:, None] + arr.radii[:, None] * np.exp(1j * check)).ravel()
        roots = vortices(arr)
        print(
            "order/guard/rank/free-wall RMS, max, relative max/radius range/positive-negative-vortices/direct-check/native-wall",
            order,
            scale,
            min(guard_s) / max(guard_s),
            np.mean(abs(trace) ** 2) ** 0.5,
            max(abs(trace)),
            max(abs(trace)) / scale,
            min(rad),
            max(rad),
            sum(roots[:, 2] > 0),
            sum(roots[:, 2] < 0),
            max(abs(trace - direct)),
            max(abs(arr.direct(wall))),
            flush=True,
        )


if __name__ == "__main__":
    main()
