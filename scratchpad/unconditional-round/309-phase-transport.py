"""Check the flux normalization and slab estimates on Dirichlet modes and paths."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.optimize import brentq, linear_sum_assignment
from scipy.special import jv, yv


PI = np.pi


def phase_weight(z):
    return np.sqrt(np.maximum(0.0, 1.0 - np.maximum(0.0, np.cos(z)) ** 2))


def smallest_weight_integral(length):
    turns, rest = divmod(length, 2 * PI)
    middle = 2 * (1 - np.cos(rest / 2)) if rest <= PI else 2 + rest - PI
    return turns * (PI + 2) + middle


def annular_profile(order, inner=4.0):
    def profile(r):
        return jv(order, inner) * yv(order, r) - yv(order, inner) * jv(order, r)

    radii = inner + np.arange(1, 201) / 20
    crossing = np.flatnonzero(profile(radii) < 0)[0]
    outer = brentq(profile, radii[crossing - 1], radii[crossing])
    return profile, inner, outer


def check_annular_transport():
    # Equal-flux samples follow the native R²/r radial law. Solve the
    # assignment independently of the radius-preserving rotation formula.
    for order in (1, 2, 4):
        profile, inner, outer = annular_profile(order)
        grid = np.linspace(inner, outer, 2001)
        density = profile(grid) ** 2 / grid
        cumulative = np.r_[0, np.cumsum((density[1:] + density[:-1]) / 2)]
        radii = np.interp((np.arange(16) + 0.5) / 16, cumulative / cumulative[-1], grid)
        angles = 2 * PI * np.arange(order) / order
        first = (radii[:, None] * np.exp(1j * angles)).ravel()
        second_moment = np.mean(abs(first) ** 2)
        for cuts in (4, 8, 32):
            step = 2 * PI / cuts
            second = first * np.exp(1j * step / order)
            costs = abs(first[:, None] - second[None, :]) ** 2
            rows, cols = linear_sum_assignment(costs)
            ratio = (order / step) ** 2 * costs[rows, cols].mean() / second_moment
            expected = np.sinc(1 / (cuts * order)) ** 2
            assert abs(ratio - expected) < 2e-13
        print(f"order {order}: 32-cut action / mass = {ratio:.9f}")

    # For order one both full sections at phases pi and zero lie beyond
    # opposite faces of |x| <= pi. The radial profile is positive between walls.
    profile, inner, outer = annular_profile(1)
    flux = quad(lambda r: profile(r) ** 2 / r, inner, outer)[0]
    # At the inner wall the phase slope along arclength is 1/inner.
    # The Bessel Wronskian gives the boundary normal derivative exactly.
    wall_coefficient = (2 / (PI * inner)) ** 2 / (3 * inner)
    for thickness in (0.01, 0.001, 0.0001):
        patch = quad(lambda r: profile(r) ** 2 / r, inner, inner + thickness)[0]
        ratio = patch / (thickness**3 * wall_coefficient)
        assert abs(ratio - 1) < thickness
    print(f"wall flux / cubic asymptote at thickness 0.0001 = {ratio:.9f}")
    nodes, weights = leggauss(96)
    radii = inner + (outer - inner) * (nodes + 1) / 2
    angular_integrals = []
    for r in radii:
        low = np.arccos(PI / r)
        high = PI - low
        theta = low + (nodes + 1) * (high - low) / 2
        native = profile(r) * np.exp(1j * theta)
        incident = np.exp(1j * r * np.cos(theta))
        top = abs(native - incident) ** 2
        bottom = abs(native.conjugate() - incident) ** 2
        angular_integrals.append((high - low) * np.dot(weights, top + bottom) / 2)
    scattered = (outer - inner) * np.dot(weights, radii * angular_integrals) / 2
    lower = 12 * flux
    assert scattered >= lower > 0
    print(f"annular slab intensity = {scattered:.9f}, analytic lower bound = {lower:.9f}")


def check_crossing_costs():
    # k=1. Paths include changes of speed, transverse excursions and reversals.
    grid = np.linspace(0, 1, 10001)
    cases = 0
    for width in (1.1, 2 * PI, 3 * PI):
        for time in (1.7, PI, 5.0):
            for sign in (-1, 1):
                argument = width + time if sign < 0 else max(width - time, 0)
                integral = smallest_weight_integral(argument)
                lower = max(0, integral - (time if sign < 0 else 0)) ** 2 / time
                if sign < 0:
                    turns = np.ceil((time + width) / (2 * PI))
                    short_slab = width**2 * np.sin(width / (4 * turns))**2 / (4 * time)
                    lower = max(lower, short_slab)
                if width == 2 * PI and time == PI:
                    upstream = 8 + 20 * np.arctan(0.5) + (2 * np.sqrt(5) - 8) * PI
                    lower = max(lower, upstream if sign < 0 else 2 * PI)
                for initial_phase in (0.0, 0.83, PI):
                    for ripple in (0.0, 0.11):
                        x = sign * width * (grid + ripple * np.sin(4 * PI * grid))
                        dx = sign * width * (1 + 4 * PI * ripple * np.cos(4 * PI * grid))
                        dy = 0.4 * np.cos(2 * PI * grid)
                        z = initial_phase + time * grid - x
                        action = np.trapezoid(phase_weight(z) ** 2 * (dx**2 + dy**2), grid) / time
                        assert action + 1e-7 >= lower
                        cases += 1
    assert np.isclose(smallest_weight_integral(PI), 2)
    assert np.isclose(smallest_weight_integral(3 * PI) - PI, 4)
    # Check the half-turn constants independently by quadrature. The straight
    # downstream crossing z=pi/2-s attains the calibrated downstream bound.
    down = quad(lambda s: 4 * phase_weight(PI / 2 - s)**2, 0, PI)[0]

    def calibration(z):
        q = phase_weight(z)
        return q * np.sqrt(q*q + 4) - q*q

    up = 2 * quad(calibration, -PI / 2, 5 * PI / 2, points=[0, PI / 2, 3 * PI / 2, 2 * PI])[0] - 4 * PI
    closed_form = 8 + 20 * np.arctan(0.5) + (2 * np.sqrt(5) - 6) * PI
    assert np.isclose(down, 2 * PI)
    assert np.isclose(up + down, closed_form) and closed_form > 12
    # Deliberately separate the coarse geometric and phase-sensitive costs.
    print(f"one-wavelength crossing constants: downstream {down:.9f}, upstream {up:.9f}")
    print(f"{cases} directed path checks passed")


if __name__ == "__main__":
    check_annular_transport()
    check_crossing_costs()
