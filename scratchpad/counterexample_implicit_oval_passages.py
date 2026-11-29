"""Illuminate a smooth affine-algebraic central oval through two ordinary sectors."""

import argparse
from fractions import Fraction as Q

import numpy as np
from scipy import linalg, optimize, special

import counterexample_offset_open_rings as ring
from counterexample_combined_layer_check import Scattering

EPSILON = 0.03


def central_radius(theta, coercive=False, linear=0.0):
    if linear:
        factor = 1 - 0.2 * np.cos(10 * theta)
        p = np.ones_like(theta)
        for _ in range(5):
            p -= (factor * p**5 + linear * (p - 1) - 1) / (5 * factor * p**4 + linear)
        return np.sqrt(p)
    if coercive:
        return (1 - 0.2 * np.cos(10 * theta)) ** (-0.1)
    cosine = np.cos(9 * theta)
    r = np.ones_like(theta)
    for _ in range(7):
        r -= (r**2 - 1 - EPSILON * r**9 * cosine) / (
            2 * r - 9 * EPSILON * r**8 * cosine
        )
    return r


def eigenfrequency(sidebands, coercive=False, linear=0.0):
    modes = 1 + (10 if coercive else 9) * np.arange(-sidebands, sidebands + 1)
    keep = modes != 1
    t = ring.grid(1536)
    r = central_radius(t, coercive, linear)
    angle = np.exp(1j * t[:, None] * modes)
    projection = angle.conj().T / len(t)

    def det_row(k):
        factors = np.exp(abs(modes) * np.log(k / 2) - special.gammaln(abs(modes) + 1))
        matrix = projection @ (angle * special.jv(abs(modes), k * r[:, None]) / factors)
        coeff = np.ones(len(modes), complex)
        coeff[keep] = linalg.solve(matrix[np.ix_(keep, keep)], -matrix[keep, sidebands])
        return (matrix @ coeff)[sidebands].real

    return optimize.brentq(det_row, 3.6, 4.0, xtol=3e-15)


def layout(inner=1.8, outer=21, coercive=False):
    deg = np.pi / 180
    starts = [18.0, 90.0] if coercive else [0.0, 80.0]
    exits = [4.5, 85.5] if coercive else [15.0, 85.0]
    return ring.sectors(
        inner,
        outer,
        0.21,
        deg * np.array(starts),
        deg * np.array(starts),
        deg * np.array(exits),
        0.052,
    )


def aperture_profile(r, axis, half, mid_axis, mid_half, outer_axis, outer_half):
    # Contract the two passages only around the radial band used in the proof.
    narrow = ring.transition(r, 3.5, 5.85) * (1 - ring.transition(r, 6.12, 8.30))
    distant = ring.transition(r, 10.84, 17.8)
    return (
        axis + (outer_axis - axis) * distant,
        half + (outer_half - half) * distant + (0.21 - 0.115) * narrow,
    )


def sheet_layout(inner=1.78, outer=21):
    deg = np.pi / 180
    return ring.sectors(
        inner,
        outer,
        0.44,
        deg * np.array([0.0, 80.0]),
        deg * np.array([140 / 9, 140 / 9 + 80]),
        deg * np.array([4.5, 85.5]),
        0.052,
    )


def sheet_apertures(r, axis, half, mid_axis, mid_half, outer_axis, outer_half):
    """The outer angle carries nine times the phase weight of the inner one."""
    between = ring.transition(r, 2.085, 3.61)
    beyond = ring.transition(r, 4.04, 7.0)
    far = ring.transition(r, 10.84, 17.8)
    axis1 = axis + (mid_axis - axis) * between
    span1 = half + (mid_half - half + 0.44 - 0.11) * between - (0.25 - 0.11) * beyond
    return axis1 + (outer_axis - axis1) * far, span1 + (outer_half - span1) * far


def certify_wide_gates(inner):
    from counterexample_mixed_oval_sheet_barrier import product_barrier, sheets

    product_barrier()
    sheets()
    pi_lo, pi_hi = Q("3.14159"), Q("3.14160")
    outer = Q(21)
    center, width = (outer + inner) / 2, (outer - inner) / 2
    for radii, opening, allowance in [
        ([Q("1.86"), Q("2.085")], Q(".44"), Q(".49")),
        ([Q("3.61"), Q("4.04")], Q(".11"), Q(".145")),
    ]:
        x = max(abs(v - center) for v in radii) / width
        half = 140 * pi_hi / 180
        assert x**80 + ((half - allowance) / (half - opening)) ** 80 < 1
    assert Q(".504") + 9 * Q(".145") + Q(".49") < 140 * pi_lo / 180
    half = Q("139.5") * pi_hi / 180
    assert ((18 - center) / width) ** 80 + (
        (half - Q(".06")) / (half - Q(".052"))
    ) ** 80 < 1
    for sign in (-1, 1):
        for m in range(10):
            if (sign, m) != (1, 0):
                assert all(
                    abs((sign * a + 72 * m - b + 360) % 720 - 360) >= 18
                    for a in (9, 171)
                    for b in (9, 171)
                )
    assert Q(".12") < pi_lo / 20
    print(
        "Verified the wider inner slots, the blocked |zw|=7.5 cross section and all nineteen real symmetry overlaps."
    )


def curves(n, sectors, power=24, profile=aperture_profile):
    t = ring.grid(n, 0.219)
    a, b = np.cos(t), np.sin(t)
    scale = (a**power + b**power) ** (1 / power)
    out = []
    for (
        axis,
        center,
        width,
        half,
        mid_axis,
        mid_half,
        outer_axis,
        outer_half,
    ) in sectors:
        r = center + width * a / scale
        middle, span = profile(
            r, axis, half, mid_axis, mid_half, outer_axis, outer_half
        )
        out.append(ring.Boundary(r * np.exp(1j * (np.pi + middle + span * b / scale))))
    return out


def certify():
    eps = Q("0.03")
    assert eps**2 != Q(4 * 7**7, 9**9)
    # Central real radial root is unique throughout this band.
    lo, hi = Q(".98"), Q("1.02")
    assert lo**2 + eps * lo**9 < 1 < hi**2 - eps * hi**9
    assert 2 * lo - 9 * eps * hi**8 > 0
    R = Q(6)
    error = 2 * (R**2 + 1) / (eps * R**9)
    assert error < Q(".00025")
    assert (1 - error) * R**9 > Q("5.99") ** 9
    # |1+(w/z)^9|<=error when |z|=R, and interchange the roles otherwise.
    assert error < Q(".00026") - Q(".00026") ** 3 / 6
    pi_lo, pi_hi = Q("3.14159"), Q("3.14160")
    center, width = Q("11.4"), Q("9.6")
    half = 140 * pi_hi / 180
    radial = max(abs((r - center) / width) for r in [Q("5.99"), R])
    assert radial**24 + ((half - Q(".14")) / (half - Q(".115"))) ** 24 < 1
    assert 18 * Q(".14") + Q(".00026") < pi_lo
    # At radius 18, the two remaining angular windows miss their transforms.
    half = 145 * pi_hi / 180
    assert ((18 - center) / width) ** 24 + (
        (half - Q(".06")) / (half - Q(".052"))
    ) ** 24 < 1
    for sign in [-1, 1]:
        for m in range(9):
            if (sign, m) == (1, 0):
                continue
            assert all(
                abs((sign * a + 40 * m - b + 180) % 360 - 180) >= 10
                for a in [15, 85]
                for b in [15, 85]
            )
    assert Q(".12") < pi_lo / 18
    print(
        "Certified smooth finite complex curve, bounded accessible projections, zero component windings and 17 separated symmetry overlaps."
    )


def certify_coercive(linear=0):
    R = Q(6)
    # u=(w/z)^5, where z is the coordinate whose modulus first hits 6.
    eps = (1 + linear * (1 + R**2)) * R**-10
    assert Q(1, 5) + eps < Q(".207")
    diff = eps + Q("0.1") * Q(".207") ** 2
    assert diff < Q(".0105")
    assert (Q("3.65") / R) ** 5 < Q(".1") - diff and (Q("3.9") / R) ** 5 > Q(
        ".1"
    ) + diff
    assert 10 * diff < Q(".106") - Q(".106") ** 3 / 6
    pi_lo, pi_hi = Q("3.14159"), Q("3.14160")
    assert Q(".98") ** 10 * Q("1.2") < 1 < Q("1.03") ** 10 * Q(".8")
    center, width = Q("11.4"), Q("9.6")
    half = 144 * pi_hi / 180
    radial = max(abs((r - center) / width) for r in [Q("3.65"), R])
    assert radial**24 + ((half - Q(".26")) / (half - Q(".21"))) ** 24 < 1
    assert 10 * Q(".26") + Q(".106") < pi_lo
    half = Q("139.5") * pi_hi / 180
    assert ((18 - center) / width) ** 24 + (
        (half - Q(".06")) / (half - Q(".052"))
    ) ** 24 < 1
    # Angles are in half-degrees; 9 and 171 denote 4.5 and 85.5 degrees.
    for sign in (-1, 1):
        for m in range(10):
            if (sign, m) == (1, 0):
                continue
            assert all(
                abs((sign * a + 72 * m - b + 360) % 720 - 360) >= 18
                for a in (9, 171)
                for b in (9, 171)
            )
    assert Q(".12") < pi_lo / 20
    print(
        "Certified coercive single real oval, phase barrier, zero component windings and 19 separated symmetry overlaps."
    )


def solve(inner, outer, n, angles, frequency, coercive=False, linear=0.0, sheet=False):
    native = (
        curves(n, sheet_layout(inner, outer), 80, sheet_apertures)
        if sheet
        else curves(n, layout(inner, outer, coercive))
    )
    direction = np.exp(1j * ring.grid(1001, 0.347))
    insert = central_radius(np.angle(direction), coercive, linear) * direction
    return ring.response_on_wall(frequency, angles, native, insert, n)


def compare_far(native, frequency, incidence, coercive=True, linear=10000):
    theta = ring.grid(480, 0.479)
    insert = ring.Boundary(central_radius(theta, coercive, linear) * np.exp(1j * theta))
    base = Scattering(native, frequency, incidence)
    boundary_data = np.r_[
        np.zeros(sum(len(body.points) for body in native)), -base.total(insert.points)
    ]
    augmented = Scattering(native + [insert], frequency, incidence, boundary_data)
    observation = ring.grid(1381, 0.387)
    old = base.far(observation)
    direct = augmented.far(observation) - old
    change = augmented.far(observation, augmented.difference_densities)
    rms = np.sqrt(np.mean(abs(change) ** 2))
    return dict(
        far_rms=float(rms),
        relative_far_rms=float(rms / np.sqrt(np.mean(abs(old) ** 2))),
        far_peak=float(max(abs(change))),
        difference_check=float(max(abs(direct - change))),
    )


def plot_sheet_geometry(path, inner, outer):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    native = curves(2400, sheet_layout(inner, outer), 80, sheet_apertures)
    theta = ring.grid(1600)
    wall = central_radius(theta, True, 10000) * np.exp(1j * theta)
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.7))
    colors = ["#426574", "#294851"]
    for ax, limit, title in zip(
        axes, (22, 4.25), ("Two open passages", "The central chamber")
    ):
        for body, color in zip(native, colors):
            ax.fill(body.points.real, body.points.imag, color=color)
        ax.fill(wall.real, wall.imag, facecolor="#e9a554", edgecolor="#904e1a", lw=1)
        ax.set(
            aspect="equal",
            xlim=(-limit, limit),
            ylim=(-limit, limit),
            xlabel="$x_1$",
            ylabel="$x_2$",
        )
        ax.set_title(title, loc="left", fontsize=12)
        ax.spines[["top", "right"]].set_visible(False)
    fig.legend(
        handles=[
            Patch(
                color=colors[0], label="Surrounding obstacles in both configurations"
            ),
            Patch(color="#e9a554", label="Insert added in the second configuration"),
        ],
        loc="lower center",
        ncol=2,
        frameon=False,
        fontsize=9,
    )
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inner", type=float)
    p.add_argument("--outer", type=float, default=21.0)
    p.add_argument("--angles", type=int, default=96)
    p.add_argument(
        "--incidence", type=float, help="use one fixed incidence angle in radians"
    )
    p.add_argument(
        "--figure", help="write the mixed-oval, two-passage geometry as a figure"
    )
    p.add_argument("--nodes", type=int, nargs="*", default=[900, 1300])
    p.add_argument("--certify", action="store_true")
    p.add_argument(
        "--far",
        action="store_true",
        help="compare the two predicted far fields at the chosen incidence",
    )
    p.add_argument(
        "--coercive",
        action="store_true",
        help="use the single real oval of the homogeneous degree-ten form",
    )
    p.add_argument(
        "--mixed",
        action="store_true",
        help="include the 10000 zw term in the degree-ten oval",
    )
    p.add_argument(
        "--sheet",
        action="store_true",
        help="use two narrow radial bands to block the secondary radial sheets of the mixed oval",
    )
    args = p.parse_args()
    if args.sheet:
        args.mixed = True
    if args.inner is None:
        args.inner = 1.78 if args.sheet else 1.8
    if args.mixed:
        args.coercive = True
    linear = 10000 if args.mixed else 0
    if args.figure:
        if not args.sheet:
            p.error("the figure requires --sheet")
        plot_sheet_geometry(args.figure, args.inner, args.outer)
    if args.certify:
        if args.sheet:
            if args.outer != 21:
                p.error("The sheet certificate assumes outer radius 21")
            certify_wide_gates(Q(str(args.inner)))
        elif (args.inner, args.outer) != (1.8, 21):
            p.error("The rational geometry certificate uses inner 1.80 and outer 21")
        if not args.sheet:
            certify_coercive(linear) if args.coercive else certify()
    if args.nodes:
        frequencies = [eigenfrequency(q, args.coercive, linear) for q in [4, 7, 10]]
        print(
            "central frequencies at sideband cutoffs 4, 7 and 10",
            frequencies,
            flush=True,
        )
        angles = (
            np.array([args.incidence])
            if args.incidence is not None
            else ring.grid(args.angles, 0.137)
        )
        for n in args.nodes:
            result = solve(
                args.inner,
                args.outer,
                n,
                angles,
                frequencies[-1],
                args.coercive,
                linear,
                args.sheet,
            )
            print(result, flush=True)
            if args.far:
                native = (
                    curves(n, sheet_layout(args.inner, args.outer), 80, sheet_apertures)
                    if args.sheet
                    else curves(n, layout(args.inner, args.outer, args.coercive))
                )
                print(
                    compare_far(
                        native, frequencies[-1], result["angle"], args.coercive, linear
                    ),
                    flush=True,
                )
