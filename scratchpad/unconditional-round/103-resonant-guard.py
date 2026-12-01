"""Check the one-moment capacity estimate against exact spherical partial waves."""

import argparse
from math import pi
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import eval_legendre, factorial2, spherical_jn, spherical_yn


def sphere_check(radius, last_order):
    orders = np.arange(last_order + 1)
    k = pi
    # The radial reference is fitted at the interior measuring sphere. All
    # higher harmonics use their pressure on the unit outer sphere.
    fit_radii = np.where(orders == 0, 0.5, 1.0)
    z = k * fit_radii
    j = spherical_jn(orders, z)
    h = j + 1j * spherical_yn(orders, z)
    ja = spherical_jn(orders, k * radius)
    scatter = ja / (ja + 1j * spherical_yn(orders, k * radius))
    pressure = j - scatter * h
    weights = 4 * pi * (2 * orders + 1)

    # Use the Wronskian to avoid loss of precision in the work difference.
    terms = weights * np.real(np.conj(pressure) * (-1j * scatter) / (k * j))
    work = terms.sum()
    jp = spherical_jn(orders, z, derivative=True)
    hp = jp + 1j * spherical_yn(orders, z, derivative=True)
    derivative_gap = k * (jp - scatter * hp - pressure * jp / j)
    direct_work = (weights * fit_radii**2 * np.real(np.conj(pressure) * derivative_gap)).sum()
    np.testing.assert_allclose(work, direct_work, rtol=2e-11)

    # The positive Hankel magnitude expansion bounds the two infinite tails
    # by geometric series. The derivation uses first omitted order >= 11.
    assert 0 < radius <= 0.08 and last_order >= 10
    ell = last_order + 1
    weight = (2 * ell + 1) / factorial2(2 * ell + 1)
    work_tail = (16 * pi / k) * weight * (k * radius)**(ell + 1)
    deficit_tail = 4 * weight * radius**(ell + 1) * (k / 4)**ell
    inner_bessel_bound = (k / 4)**orders / factorial2(2 * orders + 1)
    deficit = ((2 * orders + 1) * np.abs(scatter * h / j) * inner_bessel_bound).sum()
    minimum = 1 - deficit - deficit_tail
    assert minimum > 0
    first_dipole = brentq(lambda x: spherical_jn(1, x), 4, 5)
    coercivity = 1 - (k / first_dipole)**2
    capacity = 4 * pi * radius / (1 - radius)
    upper_ratio = (work + work_tail) / (coercivity * minimum**2 * capacity)
    return work / capacity, minimum, upper_ratio


def volume_work(radius, last_order=7):
    """Integrate the shifted energy of the pressure difference inside W."""
    energy = 0.0
    for ell in range(last_order + 1):
        fit_radius = 0.5 if ell == 0 else 1.0
        end = pi * fit_radius
        boundary_ratio = 1 + 1j * spherical_yn(ell, end) / spherical_jn(ell, end)
        ja = spherical_jn(ell, pi * radius)
        scatter = ja / (ja + 1j * spherical_yn(ell, pi * radius))
        lift = 1 - scatter * boundary_ratio

        def density(r):
            z = pi * r
            j = spherical_jn(ell, z)
            jp = spherical_jn(ell, z, derivative=True)
            if r < radius:
                w, wr = -lift * j, -pi * lift * jp
            else:
                h = j + 1j * spherical_yn(ell, z)
                hp = jp + 1j * spherical_yn(ell, z, derivative=True)
                w = scatter * (boundary_ratio * j - h)
                wr = pi * scatter * (boundary_ratio * jp - hp)
            return r**2 * abs(wr)**2 + (ell * (ell + 1) - z**2) * abs(w)**2

        integral, _ = quad(density, 0, fit_radius, points=[radius], epsabs=1e-13)
        energy += 4 * pi * (2 * ell + 1) * integral
    return energy


def plot_guard(destination):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    radius = 0.08
    k = pi

    def radial_mode(order, r):
        ja = spherical_jn(order, k * radius)
        scatter = ja / (ja + 1j * spherical_yn(order, k * radius))
        j = spherical_jn(order, k * r)
        return j - scatter * (j + 1j * spherical_yn(order, k * r))

    grid = np.linspace(-1.12, 1.12, 241)
    z, x = np.meshgrid(grid, grid)
    distance = np.hypot(z, x)
    safe_r = np.maximum(distance, radius)
    field = np.zeros(z.shape, dtype=complex)
    for order in range(19):
        field += ((2 * order + 1) * 1j**order * radial_mode(order, safe_r)
                  * eval_legendre(order, z / safe_r))

    fig, (cross, profile) = plt.subplots(1, 2, figsize=(9.2, 3.55), layout="constrained",
                                         gridspec_kw={"width_ratios": [1.13, 1]})
    surface = cross.pcolormesh(z, x, field.real, cmap="RdBu_r", vmin=-1, vmax=1,
                               shading="auto", rasterized=True)
    cross.add_patch(Circle((0, 0), 1, fill=False, color="#1b2230", lw=1.6))
    cross.add_patch(Circle((0, 0), 0.5, fill=False, color="#1b2230", lw=1.6, ls="--"))
    cross.add_patch(Circle((0, 0), radius, color="#212533"))
    cross.set(aspect="equal", xlabel="Incident direction  $x_3$  →", ylabel="$x_1$",
              title="Pressure in a slice through the sphere",
              xticks=[-1, -0.5, 0, 0.5, 1], yticks=[-1, -0.5, 0, 0.5, 1])
    fig.colorbar(surface, ax=cross, shrink=.76, label="Real total pressure", ticks=[-1, 0, 1])

    r = np.unique(np.r_[np.linspace(0, 1, 601), radius, 0.5])
    physical = np.where(r < radius, 0, radial_mode(0, np.maximum(r, radius)))
    regular = np.where(r < 0.5, radial_mode(0, 0.5) * spherical_jn(0, k*r) /
                       spherical_jn(0, k*0.5), physical)
    profile.axvspan(0, radius, color="#232940", alpha=.09, linewidth=0)
    profile.plot(r, abs(physical), color="#163956", lw=2.4, label="Sound-soft sphere")
    profile.plot(r, abs(regular), color="#b55520", ls="--", lw=1.9, label="Fitted comparison")
    probes = np.array([0.5, 1.0])
    profile.scatter(probes, abs(radial_mode(0, probes)), marker="o", facecolor="white",
                    edgecolor="#182535", lw=1.4, zorder=4, label="Measured means")
    profile.set(xlabel="Radius", ylabel="Magnitude of the spherical mean", xlim=(0, 1.04),
                ylim=(0, 1.08), title="What the interior mean fixes")
    profile.legend(frameon=False, fontsize=8)
    profile.spines[["top", "right"]].set_visible(False)
    fig.savefig(destination, dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=Path, help="write the experiment and pressure profile")
    args = parser.parse_args()
    print("radius      work/cap     min bound*    cap upper/cap*")
    for radius in (0.08, 0.04, 0.02, 0.01, 0.005):
        result = sphere_check(radius, 20)
        np.testing.assert_allclose(result, sphere_check(radius, 10), rtol=2e-11)
        np.testing.assert_allclose(volume_work(radius), result[0] * 4 * pi * radius / (1 - radius),
                                   rtol=2e-10)
        assert result[2] >= 1
        print(f"{radius:6.3f}     {result[0]:9.6f}    {result[1]:9.6f}     {result[2]:9.6f}")
    print("* Includes analytic truncation bounds. Floating-point evaluation.")
    if args.plot:
        plot_guard(args.plot)
