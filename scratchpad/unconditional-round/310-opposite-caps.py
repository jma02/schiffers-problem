"""Certify a spectral gap after choosing the lighter of two opposite caps."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
contacts = import_module("219-opposite-supports")
enclosure = import_module("231-list-two")
grid = contacts.grid

DILATION = F(1025, 1024)
CUT_HEIGHT = F(621, 200)


def check_faces():
    guard = grid.reflected(enclosure.FACETS)
    dilated_guard = [(x, y, h * DILATION) for x, y, h in guard]
    choices = list(contacts.signed_cuts(contacts.AXES, CUT_HEIGHT * DILATION))
    leaves = Counter()

    def visit(rows, depth):
        if depth >= 2:
            count, _ = grid.cut_count(rows, F(1, 6))
            if count <= 2:
                leaves[depth, 6] += 1
                return
        if depth == len(choices):
            for mesh in (8, 12):
                count, _ = grid.cut_count(rows, F(1, mesh))
                if count <= 2:
                    leaves[depth, mesh] += 1
                    return
            raise ArithmeticError(f"third mode not excluded for {rows}")
        # The complete scaled guard and set of remaining choices are
        # reflection invariant about the incident axis (up to reordering).
        options = choices[depth][:1] if depth == 1 else choices[depth]
        for row in options:
            visit(rows + [row], depth + 1)

    assert set(contacts.AXES) == {(x, -y) if x else (0, 1) for x, y in contacts.AXES}
    assert {(x, -y, h) for x, y, h in guard} == set(guard)
    visit(dilated_guard, 0)
    print(f"{sum(leaves.values())} leaves, maximum depth {max(i for i, _ in leaves)}")
    print(f"leaf counts by depth and mesh denominator: {sorted(leaves.items())}")
    return max(i for i, _ in leaves)


def area_lower(height, depth):
    # pi > 3.1415 and exp(1) < 2.719 give a rational lower bound.
    gap = DILATION**2 - 1
    strip = CUT_HEIGHT - height
    return 4 * F(31415, 10000) * gap / (F(2719, 1000) * depth * (DILATION**2 + 1 / strip**2))


def check_clipped_mode():
    """Integrate the amplitude equation and the completed square on a disk mode."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from scipy.optimize import brentq
    from scipy.special import jn_zeros, jnp_zeros, jv, jvp

    nodes, weights = leggauss(48)
    wall = jn_zeros(1, 1)[0]
    peak = jnp_zeros(1, 1)[0]
    normalizer = jv(1, peak)

    def radial(r):
        return jv(1, r) / normalizer

    angles = np.concatenate([(i + (nodes + 1) / 2) * np.pi / 2 for i in range(4)])
    angle_weights = np.tile(weights * np.pi / 4, 4)
    a1, a2, c = np.array([2, 1, 3]) / np.sqrt(14)
    for alpha in (0.125, 0.25, 0.5):
        epsilon, high = alpha / 2, 3 * alpha / 4
        B = 1 / (1 / epsilon - 1 / high)
        e2 = load = angular_loss = direct = square = 0.0
        for t, weight in zip(angles, angle_weights):
            g = np.hypot(np.cos(t), alpha * np.sin(t))
            g_prime = (alpha**2 - 1) * np.cos(t) * np.sin(t) / g
            H = (a1 * np.cos(t) + a2 * alpha * np.sin(t)) / g
            H_prime = (a2 * np.cos(t) - a1 * alpha * np.sin(t)) / g

            def crossing(level, lower, upper):
                return brentq(lambda r: radial(r)*g - level, lower, upper)

            edges = [crossing(epsilon, 0, peak), crossing(high, 0, peak),
                     crossing(high, peak, wall), crossing(epsilon, peak, wall)]
            for part, (left, right) in enumerate(zip(edges, edges[1:])):
                r = left + (nodes + 1) * (right - left) / 2
                area = weight * weights * (right - left) / 2 * r
                R = radial(r)
                rho = R * g
                rho_radial = jvp(1, r) * g / normalizer
                rho_tangent = R * g_prime / r
                theta_tangent = alpha / (r * g**2)
                if part == 1:
                    eta, derivative = 1.0, 0.0
                else:
                    eta, derivative = B * (1 / epsilon - 1 / rho), B / rho**2
                cutoff_gradient = derivative**2 * (rho_radial**2 + rho_tangent**2)
                e2 += np.dot(area, rho**2 * cutoff_gradient)
                angular_loss += np.dot(area, B * eta * rho * theta_tangent**2)
                load += np.dot(area, B * eta * rho)

                factor = (eta + rho * derivative) * (H + c)
                fr = factor * rho_radial
                ft = factor * rho_tangent + eta * rho * H_prime * theta_tangent
                direct += np.dot(area, fr**2 + ft**2 - (eta * rho * (H + c))**2)
                negative = ((H_prime * derivative * rho_radial)**2
                            + (c * eta * theta_tangent + H_prime * derivative * rho_tangent)**2)
                square += np.dot(area, rho**2 * (((H + c)**2 + H_prime**2) * cutoff_gradient
                                                  - negative))
        errors = (abs(e2 + angular_loss - load), abs(direct - square))
        assert max(errors) < 1e-9 and direct <= 2 * e2 + 1e-10
        print(f"dipole ratio {alpha}: amplitude residual {errors[0]:.3g}, "
              f"shifted form residual {errors[1]:.3g}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mode-check", action="store_true", help="only run the disk quadrature check")
    if parser.parse_args().mode_check:
        check_clipped_mode()
        sys.exit(0)
    sixth_threshold = F(1025, 1024)
    counts, cells = enclosure.spectrum.count(enclosure.FACETS, F(1, 18), sixth_threshold)
    assert (counts, cells) == ([3, 2], 18169)
    print(f"through {sixth_threshold}: {cells} half-grid cells, mode counts {counts}", flush=True)
    depth = check_faces()
    for native_height in (F(31, 10), F(3), F(11, 4)):
        area = area_lower(native_height, depth)
        if native_height == F(31, 10):
            assert area > F(8, 10**9)
        print(f"height {native_height}: cap area >= {area} / k^2 ({float(area):.6g} / k^2)")
