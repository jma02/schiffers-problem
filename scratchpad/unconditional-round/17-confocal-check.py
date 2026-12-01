"""Shoot two radial Mathieu modes to the same outer wall (a numerical check)."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import mathieu_a


def radial_zero(start, angular_value, index, tolerance):
    def ode(mu, state):
        return state[1], (angular_value - 2 * np.cosh(2 * mu)) * state[0]

    def zero(mu, state):
        return state[0]

    # solve_ivp also records the initial zero.
    zero.terminal = index + 1
    sol = solve_ivp(ode, (start, start + 4), [0, 1], events=zero,
                    rtol=tolerance, atol=tolerance / 100, max_step=0.02)
    events = sol.t_events[0]
    if len(events) != index + 1 or events[0] != start:
        raise RuntimeError("The requested radial zero was not found.")
    return events[index]


def crossing(tolerance):
    alpha, beta = mathieu_a(0, 1), mathieu_a(4, 1)

    def gap(start):
        return (radial_zero(start, beta, 1, tolerance)
                - radial_zero(start, alpha, 2, tolerance))

    left, right = 0.05, 0.5
    assert gap(left) > 0 and gap(right) < 0
    start = brentq(gap, left, right, xtol=5e-14)
    end = radial_zero(start, alpha, 2, tolerance)
    assert abs(end - radial_zero(start, beta, 1, tolerance)) < 1e-11
    return np.array([start, end])


if __name__ == "__main__":
    coarse = crossing(1e-9)
    fine = crossing(1e-11)
    assert np.max(abs(coarse - fine)) < 1e-8
    print(f"q=1, a0 versus a4: s={fine[0]:.10f}, t={fine[1]:.10f}")
    print(f"maximum change on refinement: {np.max(abs(coarse - fine)):.3g}")
