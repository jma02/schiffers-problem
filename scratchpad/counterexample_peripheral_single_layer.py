"""Kress single-layer shape derivative for separated sound-soft walls.

A zero interior continuation relates the conormal of the total field to the
negative density. Two auxiliary fields border the shape-control system.
"""

import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.special import j0, y0, jv, hankel1
import counterexample_peripheral_shapes as p
from counterexample_resonant_shape_control import Bordered


def single(x, bdy, k, one=False):

    y = bdy.points
    d = k * abs(x[:, None] - y)
    n = len(y)
    if not one:
        return 0.25j * (j0(d) + 1j * y0(d)) * bdy.weight
    np.fill_diagonal(d, 1)
    diff = (np.arange(n)[:, None] - np.arange(n)) % n
    modes = abs(np.fft.fftfreq(n, 1 / n))
    coef = np.zeros(n)
    coef[1:] = -1 / modes[1:]
    R = 2 * np.pi * np.fft.ifft(coef).real
    la = (2 * np.sin(np.arange(n) * np.pi / n)) ** 2
    la[0] = 1
    singular = -j0(d) / (4 * np.pi)
    np.fill_diagonal(singular, -1 / (4 * np.pi))
    regular = 0.25j * (j0(d) + 1j * y0(d)) - singular * np.log(la[diff])
    np.fill_diagonal(
        regular, 0.25j - (np.euler_gamma + np.log(k * bdy.speed / 2)) / (2 * np.pi)
    )
    return regular * bdy.weight + R[diff] * singular * bdy.speed


class LayerShape(Bordered):
    def __init__(self, *a, local_aux=False, **kw):
        if a[1] % 2:
            raise ValueError(
                "Kress shape solve requires an even number of nodes per owner"
            )
        super().__init__(*a, **kw)
        self.m = np.arange(-37, 38)
        self.anchor_m = np.array([1, -1])
        self.poles = np.array([0.60, 0.62j]) if local_aux else None
        self.adapt_sources = False

    def auxiliary(self, z):
        if self.poles is not None:
            return hankel1(0, p.K * abs(z[:, None] - self.poles))
        return jv(self.anchor_m, p.K * abs(z)[:, None]) * np.exp(
            1j * np.angle(z)[:, None] * self.anchor_m
        )

    def evaluate(self, x):
        from counterexample_combined_layer_check import Boundary

        if self.last is not None and np.array_equal(x, self.last):
            return
        self.last = x.copy()
        m = x[: self.outer].reshape(p.COUNT, self.width)
        pts, radial = self.points(m, self.B, self.owner_rad)
        curves = [Boundary(xx) for xx in pts.reshape(p.COUNT, -1)]
        weights = np.concatenate([b.weight for b in curves])
        normals = np.concatenate([b.normal for b in curves])
        size = len(pts)
        S = np.block(
            [[single(b.points, c, p.K, b is c) for c in curves] for b in curves]
        )
        self.sources = pts
        aux = self.auxiliary(pts)
        T = (
            hankel1(self.m, p.K * abs(pts)[:, None])
            * np.exp(-1j * np.angle(pts)[:, None] * self.m)
        ).T * (0.25j * weights)
        D = np.zeros((len(self.m), 2), complex)
        if self.poles is None:
            D[self.anchor_m + 37, np.arange(2)] = 1
        else:
            D = hankel1(self.m[:, None], p.K * abs(self.poles)) * np.exp(
                -1j * self.m[:, None] * np.angle(self.poles)
            )
        U0 = (1j**self.m) * np.exp(-1j * self.m * p.ALPHA)
        G = jv(self.anchor_m, 1.84)
        P = G[:, None] * T[self.anchor_m + 37]
        auG = G[:, None] * D[self.anchor_m + 37]
        inG = G * U0[self.anchor_m + 37]
        wave = p.incident(pts)
        if self.reference_guard is None:
            self.reference_guard = inG + P @ lu_solve(lu_factor(S), -wave)
        H = np.block([[S, aux], [P, auG]])
        lu = lu_factor(H)
        coeff = lu_solve(lu, np.r_[-wave, self.reference_guard - inG])
        q = coeff[:-2]
        loads = coeff[-2:]
        rhs = np.zeros((size + 2, self.outer), complex)
        V = np.real(np.tile(self.owner_rad, p.COUNT) * normals.conj())
        for i in range(p.COUNT):
            r = slice(i * self.owner_n, (i + 1) * self.owner_n)
            c = slice(i * self.width, (i + 1) * self.width)
            rhs[r, c] = (q[r] * V[r] * radial[i])[:, None] * self.B
        d = lu_solve(lu, rhs)
        self.loads = loads
        self.load_jac = np.vstack((d[-2:].real, d[-2:].imag))
        self.central = U0 + T @ q + D @ loads
        self.central_derivative = T @ d[:-2] + D @ d[-2:]
        gg = jv(self.m, 1.84) * np.exp(1j * self.guard_t[:, None] * self.m)
        self.guard = gg @ self.central
        r = p.R0[:, None] * np.exp(1j * np.linspace(0, 2 * np.pi, 9, endpoint=False))
        y = (p.CENTERS[:, None] + 0.23 * r).ravel()
        test = p.incident(y) + self.auxiliary(y) @ loads
        for b, v in zip(curves, q.reshape(p.COUNT, -1)):
            test += single(y, b, p.K) @ v
        self.wallpoint_error = max(abs(test))

    def unload(self, x):
        x = x.copy()
        for _ in range(15):
            self.evaluate(x)
            b = np.r_[self.loads.real, self.loads.imag]
            if max(abs(b)) < 1e-12:
                break
            dx = np.linalg.lstsq(self.load_jac, -b, rcond=1e-12)[0]
            old = np.linalg.norm(b)
            for i in range(12):
                z = x.copy()
                z[: self.outer] += dx / 2**i
                self.evaluate(z)
                if np.linalg.norm(self.loads) < old:
                    x = z
                    break
            else:
                break
        return x
