"""Bound the optimal peak pressure over every smooth encircling wall in the test band.

Run from the repository root with OPENBLAS_NUM_THREADS=1. The bounds interpolate
a finite combined layer analytically. Floating point and the forward solve are
not validated. The search for a suitable circle and ray does not affect either
inequality: afterwards both are evaluated on their full continuous ranges.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from path_bounds import RECORD, chord_minimum, field_at, native_solution
from scipy.optimize import root
from scipy.special import gammaln, hankel1, jv, jvp

INNER, OUTER = 0.55, 1.45
TRACE, GUARD = 1.55, 1.72
FIT, BUFFER, SAMPLES = 55, 180, 1024


def ratio_bound(k, degree, r, reference):
    """Upper bound on |J_m(ks)/J_m(k reference)| throughout 0 <= s <= r."""
    m = np.asarray(degree, dtype=float)
    first = (k * reference / 2) ** 2 / (m + 1)
    if np.any(first >= 1):
        raise ValueError("Use the alternating-series lower bound only at high orders")
    return (r / reference) ** m / (1 - first)


def bessel_bound(k, degree, r):
    m = abs(np.asarray(degree))
    return np.exp(np.minimum(0, m * np.log(k * r / 2) - gammaln(m + 1)))


def finite_series(sol):
    k = sol.k
    guard_bound = 1.0
    for wall, mu in zip(sol.boundaries, sol.densities):
        distance = abs(wall.points) - GUARD
        assert min(distance) > 0
        kernel = k * (abs(hankel1(0, k * distance)) + abs(hankel1(1, k * distance))) / 4
        guard_bound += np.dot(abs(mu) * wall.weight, kernel)
    theta = 2 * np.pi * np.arange(SAMPLES) / SAMPLES
    trace = field_at(sol, TRACE * np.exp(1j * theta))
    dft = np.fft.fft(trace) / SAMPLES
    m = np.arange(-FIT, FIT + 1)
    a = dft[m] / jv(abs(m), k * TRACE)

    # All aliases contributing to any |m| <= BUFFER are among |l| >= N-BUFFER.
    start = SAMPLES - BUFFER
    alias = 2 * guard_bound * ratio_bound(k, start, TRACE, GUARD) / (1 - TRACE / GUARD)
    lo = bessel_bound(k, m, OUTER) / abs(jv(abs(m), k * TRACE))
    low_error = alias * lo.sum()
    mid = np.arange(FIT + 1, BUFFER + 1)
    mid_error = np.dot(
        abs(dft[mid]) + abs(dft[-mid]) + 2 * alias, ratio_bound(k, mid, OUTER, TRACE)
    )
    high_error = (
        2 * guard_bound * ratio_bound(k, BUFFER + 1, OUTER, GUARD) / (1 - OUTER / GUARD)
    )
    return m, a, low_error + mid_error + high_error


def saddle(k, m, a):
    def gradient(z):
        r, t = z
        az = a * np.exp(1j * m * t)
        terms = az * jv(abs(m), k * r)
        u = terms.sum()
        dr = np.dot(az, k * jvp(abs(m), k * r))
        dt = np.dot(1j * m, terms)
        return np.real(np.conj(u) * np.array([dr, dt]))

    result = root(gradient, [1.0, np.deg2rad(136)], tol=1e-12)
    if np.linalg.norm(gradient(result.x)) > 1e-8:
        raise RuntimeError("Could not locate a comparison circle and ray")
    r, theta = result.x
    assert INNER < r < OUTER
    return r, theta


def check(record, nodes, adapted, count, plot):
    sol = native_solution(record, nodes, adapted)
    k = sol.k
    m, a, remainder = finite_series(sol)
    radius, theta = saddle(k, m, a)
    ar = a * np.exp(1j * m * theta)
    ac = a * jv(abs(m), k * radius)
    # Use an FFT on the uniform angular grid starting at this ray.
    bins = np.zeros(count, dtype=complex)
    bins[m] = ac * np.exp(1j * m * theta)
    on_circle = np.fft.ifft(bins) * count
    d2circle = np.dot(abs(ac), m * m)
    upper = max(abs(on_circle)) + d2circle * (2 * np.pi / count) ** 2 / 8 + remainder

    rr = np.linspace(INNER, OUTER, count + 1)
    on_ray = jv(abs(m), k * rr[:, None]) @ ar
    d2ray = (k / 2) ** 2 * np.dot(
        abs(a),
        bessel_bound(k, abs(m) - 2, OUTER)
        + 2 * bessel_bound(k, m, OUTER)
        + bessel_bound(k, abs(m) + 2, OUTER),
    )
    lower = (
        chord_minimum(on_ray) - d2ray * ((OUTER - INNER) / count) ** 2 / 8 - remainder
    )
    assert 0 < lower < upper
    print(
        f"{nodes} {'adapted' if adapted else 'balanced'} nodes; radius {radius:.9f}, "
        f"ray {np.rad2deg(theta):.6f} deg, uniform series error {remainder:.2g}, "
        f"optimal peak in [{lower:.10f}, {upper:.10f}], width {upper - lower:.2g}",
        flush=True,
    )
    if plot:
        plot_saddle(k, m, ar, ac, radius, theta)
    return lower, upper


def plot_saddle(k, m, ar, ac, radius, theta):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (geom, curve) = plt.subplots(
        1,
        2,
        figsize=(8.8, 3.65),
        layout="constrained",
        gridspec_kw={"width_ratios": [1, 1.5]},
    )
    angles = np.linspace(0, 2 * np.pi, 440)
    color1, color2 = "#ac4925", "#126774"
    for r in (INNER, OUTER):
        geom.plot(r * np.cos(angles), r * np.sin(angles), c=".62", ls=":", lw=1)
    geom.plot(
        radius * np.cos(angles), radius * np.sin(angles), c=color2, label="Trial wall"
    )
    x = np.array([INNER, OUTER]) * np.exp(1j * theta)
    geom.plot(x.real, x.imag, c=color1, lw=2.5, label="Crossing path")
    z = radius * np.exp(1j * theta)
    geom.scatter(z.real, z.imag, c="#202020", s=20, zorder=4)
    geom.set(
        aspect="equal",
        xlabel=r"$x_1$",
        ylabel=r"$x_2$",
        title="Wall and path in the search band",
    )
    geom.legend(loc="lower right", fontsize=8, framealpha=0.96)
    s = np.linspace(-0.175, 0.175, 1001)
    radial = jv(abs(m), k * (radius + s[:, None])) @ ar
    tangential = np.exp(1j * (s[:, None] / radius + theta) * m) @ ac
    curve.plot(s, abs(radial), c=color1, label="Along the crossing path")
    curve.plot(s, abs(tangential), c=color2, label="Along the trial wall")
    height = abs(np.dot(ac, np.exp(1j * m * theta)))
    curve.scatter(0, height, c="#202020", zorder=4, s=22)
    curve.annotate(
        f"{height:.5f}", (0, height), xytext=(8, 12), textcoords="offset points"
    )
    curve.set(
        xlabel="Signed distance from the intersection",
        ylabel="Total pressure magnitude",
        title="Minimum along the path, maximum along the wall",
    )
    curve.legend(fontsize=8)
    curve.spines[["right", "top"]].set_visible(False)
    fig.savefig(
        Path(__file__).with_suffix(".pdf"),
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nodes", nargs="+", type=int, default=[1400, 3000])
    p.add_argument("--adapted", nargs="*", type=int, default=[3000])
    p.add_argument("--samples", type=int, default=32768)
    args = p.parse_args()
    if args.samples <= 2 * FIT or any(
        n < 4 or n % 2 for n in args.nodes + args.adapted
    ):
        p.error("Use an even boundary mesh and more than 110 interpolation samples")
    record = json.loads(RECORD.read_text())
    for j, n in enumerate(args.nodes):
        check(record, n, False, args.samples, j == len(args.nodes) - 1)
    for n in args.adapted:
        check(record, n, True, args.samples, False)
