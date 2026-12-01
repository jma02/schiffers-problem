"""Finite combined-layer evaluations and interpolation bounds for the saved host."""

from math import comb
from pathlib import Path
import sys

import numpy as np
from scipy.special import hankel1

SCRATCH = Path(__file__).resolve().parents[1]
RECORD = SCRATCH / "counterexample_direct_far_candidate.json"
sys.path.insert(0, str(SCRATCH))
from counterexample_combined_layer_check import Boundary, Scattering
from counterexample_product_gap_control import native_boundaries


ESCAPE_VERTICES = np.array([0j, -0.4 + 4j, -0.1 + 11j, 1.5 + 18j, 2 + np.sqrt(572)*1j])


def native_solution(record, nodes, adapted=False):
    if adapted:
        from counterexample_direct_far_control import FarFit
        fit = FarFit(record, nodes, 80, 64, .37, record["insert_parameters"], adapt=True)
        points, _ = fit.model.geometry(np.array(record["x"][:-1]))
        curves = [Boundary(z) for z in np.split(points, 2)]
    else:
        curves = native_boundaries(record, nodes, balanced=True)
    return Scattering(curves, record["k"], record["x"][-1])


def field_at(solution, points):
    return np.concatenate([solution.total(points[i:i+64]) for i in range(0, len(points), 64)])


def chord_minimum(values):
    a, step = values[:-1], np.diff(values)
    t = np.clip(-(a.conj()*step).real / np.maximum(abs(step)**2, 1e-300), 0, 1)
    return min(abs(a+t*step))


def kernel_derivatives(k, rho, maximum):
    """Bounds for arbitrary mixed unit directional derivatives of the outgoing Green kernel."""
    hankel = abs(hankel1(np.arange(maximum+1)[:, None], k*rho))
    return [sum(comb(j, l)*hankel[abs(j-2*l)] for l in range(j+1))*(k/2)**j/4
            for j in range(maximum+1)]


def scattered_second(solution, a, b):
    bound = 0.
    for wall, mu in zip(solution.boundaries, solution.densities):
        t = np.clip(((wall.points-a)/(b-a)).real, 0, 1)
        distance = abs(wall.points - (a + t*(b-a)))
        # Nicholson's integral gives monotone Hankel moduli on positive radii.
        _, _, g2, g3 = kernel_derivatives(solution.k, distance, 3)
        bound += np.dot(abs(mu)*wall.weight, g3 + solution.k*g2)
    return bound


def check_line(solution, points):
    """Continuous lower bound on a straight segment sampled in uniform steps."""
    second = solution.k**2 + scattered_second(solution, points[0], points[-1])
    values = field_at(solution, points)
    error = second * abs(points[1]-points[0])**2 / 8
    return values, chord_minimum(values)-error, error
