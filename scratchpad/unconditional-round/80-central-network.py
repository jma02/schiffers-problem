"""Check the circle and four spokes of a central fluid network on the saved host.

From the repository root, run with OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1.
The estimates interpolate the finite combined layers. Mesh agreement, geometry
clearance, and the previously computed path from the origin to infinity are
distinct parts of the numerical exclusion argument.
"""

import argparse
import json

import numpy as np
from scipy.special import jn_zeros
from path_bounds import RECORD, check_line, chord_minimum, field_at, kernel_derivatives, native_solution

ANGLES = np.array([60., 150., 240., 330.])
PANELS = 64


def circle_bound(solution, radius, intervals):
    """Lower bound by angular panels, with second derivatives in radians."""
    angles = np.linspace(0, 2*np.pi, intervals + 1)
    values = field_at(solution, radius * np.exp(1j * angles))
    half_panel = np.pi / PANELS
    per_panel = intervals // PANELS
    errors, lower = [], []
    for j in range(PANELS):
        middle = (2*j + 1) * half_panel
        k = solution.k
        second = k*radius + (k*radius)**2
        for wall, mu in zip(solution.boundaries, solution.densities):
            # Exact nearest distance of each source to this circular arc.
            source_radius = abs(wall.points)
            separation = abs(np.angle(wall.points * np.exp(-1j * middle)))
            gap = np.maximum(separation - half_panel, 0)
            distance = np.hypot(source_radius-radius,
                                2*np.sqrt(source_radius*radius) * np.sin(gap/2))
            _, g1, g2, g3 = kernel_derivatives(k, distance, 3)
            # d²_theta U = D²U[x',x'] + DU[x''], with |x'|=|x''|=R.
            # g_l bounds an arbitrary l-fold unit directional derivative of Phi.
            kernel = radius**2*(g3 + k*g2) + radius*(g2 + k*g1)
            second += np.dot(abs(mu)*wall.weight, kernel)
        error = second * (2*np.pi/intervals)**2 / 8
        segment = values[j*per_panel:(j+1)*per_panel+1]
        errors.append(error)
        lower.append(chord_minimum(segment) - error)
    return values, min(lower), np.array(errors)


def continuous_difference(old, new):
    old_values, _, old_errors = old
    new_values, _, new_errors = new
    delta = abs(new_values-old_values)
    endpoint_max = np.maximum(delta[:-1], delta[1:])
    panels = endpoint_max.reshape(len(new_errors), -1)
    return max(delta), max(panels.max(axis=1) + old_errors + new_errors)


def check(record, nodes, radius, intervals, spoke_intervals, adapted=False):
    solution = native_solution(record, nodes, adapted)
    min_radius = min(np.min(abs(wall.points)) for wall in solution.boundaries)
    assert min_radius > radius
    results = []
    for angle in ANGLES:
        tip = radius*np.exp(1j*np.deg2rad(angle))
        z = np.linspace(0j, tip, spoke_intervals+1)
        values, lower, error = check_line(solution, z)
        results.append((values, lower, np.array([error])))
    results.append(circle_bound(solution, radius, intervals))
    print(f"{nodes} {'adapted' if adapted else 'balanced'} nodes per component, "
          f"source minimum radius {min_radius:.9f}, "
          f"|U(0)|={abs(results[0][0][0]):.9f}", flush=True)
    print("Continuous finite-layer lower bounds on spokes",
          np.array([result[1] for result in results[:-1]]), flush=True)
    circle, lower, errors = results[-1]
    print(f"Circle sampled min {min(abs(circle)):.9f}, continuous lower {lower:.9f}, "
          f"largest panel interpolation error {max(errors):.7f}", flush=True)
    assert min(result[1] for result in results) > 0
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=int, nargs="+", default=[1400, 3000])
    parser.add_argument("--adapted", type=int, nargs="*", default=[3000])
    parser.add_argument("--radius", type=float, default=1.75)
    parser.add_argument("--circle-intervals", type=int, default=8192)
    parser.add_argument("--spoke-intervals", type=int, default=1024)
    args = parser.parse_args()
    if (args.radius <= 0 or args.spoke_intervals < 1
            or args.circle_intervals < PANELS or args.circle_intervals % PANELS
            or any(n < 4 or n % 2 for n in args.nodes + args.adapted)):
        parser.error("Use an even native mesh, positive radius and spoke count, "
                     "and a positive multiple of 64 circle intervals.")
    record = json.loads(RECORD.read_text())
    twice_disk = 2*np.pi*(jn_zeros(0, 1)[0]/record["k"])**2
    sector_area = np.pi*args.radius**2/4
    print(f"R={args.radius:g}, spokes {ANGLES} degrees, sector area {sector_area:.9f}, "
          f"two first-eigenvalue disk areas {twice_disk:.9f}", flush=True)
    assert sector_area < twice_disk
    previous = None
    meshes = [(n, False) for n in args.nodes] + [(n, True) for n in args.adapted]
    for nodes, adapted in meshes:
        results = check(record, nodes, args.radius, args.circle_intervals,
                        args.spoke_intervals, adapted)
        if previous is not None:
            diffs = np.array([continuous_difference(h0, h1)
                              for h0, h1 in zip(previous, results)])
            print("Maximum sampled complex changes, spokes and circle", diffs[:, 0])
            print("Continuous complex change upper bounds", diffs[:, 1], flush=True)
        previous = results


if __name__ == "__main__":
    main()
