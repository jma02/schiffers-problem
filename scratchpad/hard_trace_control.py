"""Positive Neumann trace and thin resonant annulus controls, at k=1."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import h1vp, hankel1, jnp_zeros, jvp, yvp


def disk_fields(a, r, m, order, theta):
    n = np.arange(order + 1)
    # Incident plane kept exact; only its outgoing correction is truncated.
    c = -(2 - (n == 0)) * (1j ** n) * jvp(n, a) / h1vp(n, a)
    hn = c * hankel1(n, r)
    hnp = c * h1vp(n, r)
    values, grads = [], []
    for alpha in 2 * np.pi * np.arange(m) / m:
        angle = theta - alpha
        cos_n = np.cos(n[:, None] * angle)
        sin_n = np.sin(n[:, None] * angle)
        inc = np.exp(1j * r * np.cos(angle))
        values.append(inc + hn @ cos_n)
        radial = 1j * np.cos(angle) * inc + hnp @ cos_n
        tangent = -1j * np.sin(angle) * inc - (n * hn) @ sin_n / r
        grads.append(np.stack((radial, tangent), axis=-1))
    return np.array(values), np.array(grads)


def wall_filter(a, m, theta):
    # Wronskian trace for the angular orders surviving the discrete average.
    n = np.arange(m, 101, m)
    return 1 + 2 * (1j ** n * h1vp(0, a) / h1vp(n, a)) @ np.cos(n[:, None] * theta)


def disk_check(a, m):
    theta = np.linspace(0, 2 * np.pi, 257, endpoint=False)
    b0 = 2j / (np.pi * a * h1vp(0, a))
    u, grad = disk_fields(a, a, m, 72, theta)
    combined = u.mean(axis=0) / b0
    wall_error = np.max(abs(combined - wall_filter(a, m, theta)))
    neumann_error = np.max(abs(grad[:, :, 0]))
    assert wall_error < 2e-11 and neumann_error < 2e-11
    assert combined.real.min() > 0.85 and (u[0] / b0).real.min() < -1

    collar_min, frame_min = np.inf, np.inf
    for gap in (-0.20, -0.02, 0.02, 0.20):
        u, grad = disk_fields(a, a + gap, m, 72, theta)
        collar_min = min(collar_min, (u.mean(axis=0) / b0).real.min())
        # Normal column vanishes ON the wall; test the divided normal off it.
        grad[:, :, 0] /= gap
        frames = np.concatenate((grad.real, grad.imag), axis=0).transpose(1, 0, 2)
        frame_min = min(frame_min, np.linalg.svd(frames, compute_uv=False)[:, -1].min())
    assert collar_min > 0.80 and frame_min > 0.5
    print(f"ka={a:.8f}, {m} waves: wall min Re={combined.real.min():.6f}, "
          f"collar min Re={collar_min:.6f}, divided frame min={frame_min:.6f}, "
          f"filter error={wall_error:.2e}, Neumann residual={neumann_error:.2e}")


def annulus_check(h):
    ell = 3

    def outer_slope(a):
        return yvp(ell, a) * jvp(ell, a + h) - jvp(ell, a) * yvp(ell, a + h)

    a = brentq(outer_slope, ell - h, ell, xtol=2e-14)

    def ode(r, y):
        return [y[1], -(y[1] / r) - (1 - (ell / r) ** 2) * y[0]]

    sol = solve_ivp(ode, (a, a + h), [1., 0.], method="DOP853", rtol=1e-12, atol=1e-14)
    slope = abs(sol.y[1, -1])
    assert sol.success and ell - h < a < ell and slope < 1e-12
    print(f"width={h:g}, inner radius={a:.9f}, radial Neumann residual={slope:.2e}")


def green_probe_check():
    wall, inner = 2.4, 1.2

    def reflected_derivative(a, t, order):
        n = np.arange(order + 1)
        return -0.25j * np.sum((2 - (n == 0)) * jvp(n, a) * hankel1(n, wall + t)
                               * (h1vp(n, wall) / h1vp(n, a)))

    for t in (0.8, 0.2, 0.05, 0.0125, 0.003125):
        free = 0.25j * hankel1(1, t)
        reflected = reflected_derivative(inner, t, 56)
        assert abs(reflected - reflected_derivative(inner, t, 36)) < 1e-12
        assert abs(reflected) < 0.08
        # At a fixed comfortable separation we can resolve the true-wall cancellation.
        if t == 0.8:
            assert abs(free + reflected_derivative(wall, t, 96)) < 1e-12
        scaled = t * abs(free + reflected)
        if t < 0.02:
            assert abs(scaled - 1 / (2 * np.pi)) < 2e-5
        print(f"pole gap={t:g}, buried reflection={abs(reflected):.8f}, "
              f"scaled total derivative={scaled:.8f}")


if __name__ == "__main__":
    disk_check(12, 16)
    disk_check(jnp_zeros(3, 3)[-1], 20)  # Exact interior Neumann resonance.
    for width in (0.3, 0.03, 0.003):
        annulus_check(width)
    green_probe_check()
