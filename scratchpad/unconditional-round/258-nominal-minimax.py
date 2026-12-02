"""Floating-point projective minimization on zero-offset rear contact sites."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
rear = import_module("254-rear-projective")
front = rear.front
pair = rear.pair
ROWS = sorted(
    {tuple(row) for row in rear.ROWS}
    | {
        (32 * l, e, 16 * k)
        for l in (2, 3, 4, 5, 6, 8, 12)
        for e in (40, 104, 166, 207)
        for k in (2, 4, 6, 8, 10, 12)
    }
)
SITES = [
    F(-51, 20),
    F(-5, 2),
    F(-19, 8),
    F(-9, 4),
    F(-17, 8),
    F(-2),
    F(-7, 4),
    F(-3, 2),
    F(-11, 8),
    F(-21, 16),
]
RHO = [0.07, 0.1, 0.13, 0.16, 0.2, 0.24, 0.29, 0.35, 0.5, 0.75, 1.0]


def directions():
    x, y = np.meshgrid(np.linspace(-1.0, 1.0, 25), np.linspace(-1.0, 1.0, 25))
    result = []
    for j in range(3):
        v = np.ones((x.size, 3))
        v[:, (j + 1) % 3] = x.ravel()
        v[:, (j + 2) % 3] = y.ravel()
        result.extend(v / np.linalg.norm(v, axis=1)[:, None])
    return np.array(result)


def fit_forms(bank, x):
    C, S, P, *_ = pair.location(x, x, F(0), F(0))
    with patch.multiple(front, ROWS=ROWS, setup=lambda: (pair.w, bank)):
        (K, _), (D, _), M = front.features((C, S, P))
    F0, L = K[:, 3:], K[:, :3]
    gram = F0 @ F0.swapaxes(-1, -2)
    linear = D - F0 @ L.swapaxes(-1, -2)
    mass = M.mid() - L @ L.swapaxes(-1, -2)
    phase = bank[0]
    u, v = phase.re.mid(), phase.im.mid()
    center = front.CENTER
    T = np.zeros((len(u), 3, 3))
    T[:, 0, 0] = 1
    T[:, 1] = np.column_stack((u * center.real + v * center.imag, u, v))
    T[:, 2] = np.column_stack((-v * center.real + u * center.imag, -v, u))

    def forms(rho):
        t = front.transfer(rho)
        rhs = t @ linear
        H = mass + rhs.swapaxes(-1, -2) @ np.linalg.solve(t @ gram @ t.T, rhs)
        return T.swapaxes(-1, -2) @ H @ T

    return forms


def minimize_common(mats, dirs, dots):
    grid = (dots @ mats.reshape(-1, 9).T).max(axis=1)
    best = np.inf
    # One local minimization from the best grid direction in each projective chart.
    for j in range(3):
        selected = np.flatnonzero(np.argmax(abs(dirs), axis=1) == j)
        idx = selected[np.argmin(grid[selected])]

        def ineq(v):
            return v[3] - np.einsum("i,kij,j->k", v[:3], mats, v[:3])

        def jac(v):
            return np.column_stack((-2 * (mats @ v[:3]), np.ones(len(mats))))

        result = minimize(
            lambda v: v[3],
            [*dirs[idx], grid[idx]],
            jac=lambda v: [0, 0, 0, 1],
            constraints=[
                {"type": "ineq", "fun": ineq, "jac": jac},
                {
                    "type": "eq",
                    "fun": lambda v: v[:3] @ v[:3] - 1,
                    "jac": lambda v: np.r_[2 * v[:3], 0],
                },
            ],
            method="SLSQP",
            options={"maxiter": 55, "ftol": 1.0e-10},
        )
        h = result.x[:3] / np.linalg.norm(result.x[:3])
        best = min(best, np.einsum("i,kij,j->k", h, mats, h).max())
    return best


def run(a, dirs, dots):
    pair.A = a
    pair.setup.cache_clear()
    pair.setup()
    pair.location.cache_clear()
    base = pair.lib.BASE_BANK(a, 0, 1)
    bank = pair.lib.augment(a, tuple(v[:0] for v in base), ROWS)
    for x in SITES:
        forms = fit_forms(bank, x)
        _y, s, _ = pair.spline.graph(x)
        curve = pair.spline.graph(x - F(1, 100000))[2]
        low = float(-curve / (1 + s * s - curve))
        score, rho = min(
            (minimize_common(forms(r), dirs, dots), r)
            for r in sorted({low, *[v for v in RHO if v >= low]})
        )
        print(a, x, f"{rho:.8f}", f"{score:.6f}", sep="\t", flush=True)


if __name__ == "__main__":
    dirs = directions()
    dots = (dirs[:, :, None] * dirs[:, None, :]).reshape(-1, 9)
    print("radius", "abscissa", "curvature", "nominal_margin", sep="\t")
    for a in (F(56, 25), F(9, 4), F(227, 100)):
        run(a, dirs, dots)
