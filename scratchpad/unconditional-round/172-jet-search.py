"""Explore supporting wall contacts, including the sign of curvature. Floating point only."""

import argparse

import numpy as np
from scipy.special import hankel1, jv, yv


def distances(mean, gram, budget):
    """Subtract the two linear constraints, then test every nonnegative curvature."""
    first = gram[:, :2, :2]
    projected = np.linalg.solve(first, mean[:, :2, None])[:, :, 0]
    remaining = budget - np.einsum("bi,bi->b", mean[:, :2].conj(), projected).real
    cross = gram[:, 2:, :2]
    conditioned = mean[:, 2:] - (cross @ projected[:, :, None])[:, :, 0]
    cov = gram[:, 2:, 2:] - cross @ np.linalg.solve(first, gram[:, :2, 2:])
    # For s>=0 the numerator is |m_h - s m_v|² - remaining * Var(h - s v).
    const = abs(conditioned[:, 0]) ** 2 - remaining * cov[:, 0, 0].real
    quad = abs(conditioned[:, 1]) ** 2 - remaining * cov[:, 1, 1].real
    linear = (
        -2
        * (conditioned[:, 0] * conditioned[:, 1].conj() - remaining * cov[:, 0, 1]).real
    )
    interior = linear + 2 * np.sqrt(np.maximum(quad, 0) * np.maximum(const, 0))
    excluded = (remaining < 0) | ((const > 0) & (quad > 0) & (interior > 0))
    return remaining < 0, excluded


class JetScan:
    def __init__(self, radius, radii, angles, order=20):
        self.m = np.arange(-order, order + 1)
        n = abs(self.m)
        self.q = []
        for lam in (2, 2.5, 3, 3.5, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 48):
            weights = jv(n, radius) / (lam * jv(n, radius) - yv(n, radius))
            if np.all(weights > 0):
                self.q.append(
                    (weights, -(lam + 1j) / 2, (1 + lam**2) * sum(weights) / 4)
                )
        self.rs, self.angles = radii, angles
        self.r, self.t = np.meshgrid(radii, angles, indexing="ij")
        self.r, self.t = self.r.ravel(), self.t.ravel()
        self.h = hankel1(n, radii[:, None])
        self.dh = n * self.h / radii[:, None] - hankel1(n + 1, radii[:, None])
        self.ddh = (n * n / radii[:, None] ** 2 - 1) * self.h - self.dh / radii[:, None]

    def scan(self, nx, ny, block=512):
        length = np.hypot(nx, ny)
        vx, vy = nx / length, ny / length
        tx, ty = vy, -vx
        upper = np.full(2, self.rs[0] * length)
        positions = np.zeros((2, 2))
        n, m = abs(self.m), self.m
        for start in range(0, len(self.r), block):
            idx = np.arange(start, min(start + block, len(self.r)))
            radius, theta = self.r[idx, None], self.t[idx, None]
            cos, sin = np.cos(theta), np.sin(theta)
            support = (radius * (nx * cos + ny * sin))[:, 0]
            keep = support >= upper.min()
            if not keep.any():
                continue
            idx, radius, theta, cos, sin, support = (
                z[keep] for z in (idx, radius, theta, cos, sin, support)
            )
            h, hp, hpp = (
                z[idx // len(self.angles)] for z in (self.h, self.dh, self.ddh)
            )
            tr, tt = tx * cos + ty * sin, -tx * sin + ty * cos
            vr, vt = vx * cos + vy * sin, -vx * sin + vy * cos
            vals = np.stack(
                (
                    h,
                    tr * hp + tt * 1j * m * h / radius,
                    tr**2 * hpp
                    + 2 * tr * tt * 1j * m * (hp - h / radius) / radius
                    + tt**2 * (hp / radius - m * m * h / radius**2),
                    vr * hp + vt * 1j * m * h / radius,
                ),
                axis=1,
            )
            weight = 1j**n * np.exp(1j * theta * m)
            plane = np.exp(1j * radius * cos) * np.array(
                [1, 1j * tx, -(tx**2), 1j * vx]
            )
            excluded = np.zeros((2, len(idx)), dtype=bool)
            for q, center, budget in self.q:
                mean = plane + center * (vals @ (q * weight)[:, :, None])[:, :, 0]
                gram = (vals * q) @ vals.conj().transpose(0, 2, 1)
                basic, joint = distances(mean, gram, budget)
                excluded |= np.stack((basic, joint))
            for i in range(2):
                observed = np.where(excluded[i], -np.inf, support)
                j = np.argmax(observed)
                if observed[j] > upper[i]:
                    upper[i] = observed[j]
                    positions[i] = [radius[j, 0], theta[j, 0]]
        return upper, positions


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("radius", type=float)
    ap.add_argument("slopes", type=float, nargs="+")
    ap.add_argument("--dr", type=float, default=0.08)
    ap.add_argument("--angles", type=int, default=256)
    args = ap.parse_args()
    scan = JetScan(
        args.radius,
        np.arange(2.5, 20, args.dr),
        np.linspace(-np.pi, np.pi, args.angles, endpoint=False),
    )
    for slope in args.slopes:
        normal = (slope, 1) if abs(slope) < 100 else (np.sign(slope), 0)
        bounds, pts = scan.scan(*normal)
        print(
            f"{args.radius:g} {normal} grid supports (first,second) {bounds.round(4)}; second at {pts[1].round(4)}",
            flush=True,
        )
