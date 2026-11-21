"""Floating survey of the exact twofold-symmetric centered modal bound."""
from pathlib import Path
import sys

import numpy as np

shared = next(p for p in Path(__file__).resolve().parents if (p / "recentered_search.py").exists())
sys.path.insert(0, str(shared))
from recentered_search import polys


def survey(a):
    order = 13
    radii = np.linspace(3.8, 15, 226)
    mu = np.linspace(-1, 1, 281)
    raw, legendre, hankel = polys(a, radii, mu, order)
    angular = (1 + np.polynomial.legendre.legvander(2 * mu**2 - 1, order).T) / 2
    plane = np.exp(-1j * radii[:, None] * (1 - mu))
    best = np.full_like(plane.real, -1e8)
    for eta in np.geomspace(max(-np.min(raw) + 0.002, 0.01), 22, 65):
        weights = (2 * np.arange(order + 1) + 1) / (raw + eta)
        center = ((-1 + 1j * eta) / 2) * ((hankel.T * weights) @ legendre)
        rad2 = np.maximum(0, ((1 + eta**2) * sum(weights) / 4) * ((abs(hankel.T)**2 * weights) @ angular))
        best = np.maximum(best, abs(plane + center) - np.sqrt(rad2))
    bad = best <= 0
    axial = (radii[:, None] * mu)[bad]
    radial = (radii[:, None] * np.sqrt(1 - mu**2))[bad]
    lo, hi = min(axial.min(), -radii[0]), max(axial.max(), radii[0])
    width = max(radial.max(), radii[0])
    eigenvalues = sorted((j / width)**2 + (n * np.pi / (hi - lo))**2
                         for j in (2.4048256, 5.1356223, 5.5200781)
                         for n in (1, 2, 3))
    print(f"a={a:.4f} radial={width:.4f} axial=[{lo:.4f},{hi:.4f}] "
          f"lambda3={eigenvalues[2]:.5f}", flush=True)


if __name__ == "__main__":
    for radius in (2.20, 2.23, 2.25, 2.28, 2.30, 2.35, 2.40):
        survey(radius)
