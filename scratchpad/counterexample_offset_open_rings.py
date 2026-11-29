"""Test a resonant ninefold insert between two smooth open rings.

Complex characteristic access and component winding are tested in the angular
parameter of the insert. The forward solves use only ordinary Dirichlet walls.
"""

import argparse

import numpy as np
from scipy import linalg, optimize, special

from counterexample_combined_layer_check import Boundary, grid, matrix_block


DEGREE = 9
RIPPLE = 0.05
RAY_RADIUS = 1.8
SLOTS = np.array([0.0, np.pi / 4.0])
CENTERS = np.array([2.76, 8.94])
THICKNESS = np.array([0.82, 2.45])


def radial(t):
    return 1 + RIPPLE * (t**DEGREE + t**-DEGREE) / 2


def transition(radius, lo=3.4, hi=7.0):
    x = np.clip((np.asarray(radius) - lo) / (hi - lo), 0.0, 1.0)
    # C^3 joins. The permitted apertures differ on the two radial bands.
    return x**4 * (35 - 84 * x + 70 * x**2 - 20 * x**3)


def channel_turn(radius, twist):
    # All points of the complex barrier project outside this radial interval.
    # The fourth power joins the constant pieces in C^3.
    x = np.clip((np.asarray(radius) - 3.4) / 3.6, 0.0, 1.0)
    return twist * (4 * x * (1 - x)) ** 4


def polar_parts(z, slot, center, width, half_angle, twist):
    return (abs(z) - center) / width, np.angle(
        -z * np.exp(-1j * (slot + channel_turn(abs(z), twist)))
    ) / half_angle


def obstruction(z, layout, power, twist):
    levels = []
    for (
        slot,
        center,
        width,
        half_angle,
        end_slot,
        end_half,
        outer_slot,
        outer_half,
    ) in layout:
        axis, half = sector_angles(
            abs(z), slot, half_angle, end_slot, end_half, outer_slot, outer_half
        )
        x, y = polar_parts(z, axis, center, width, half, twist)
        levels.append(x**power + y**power)
    return np.minimum.reduce(levels) <= 1


def sector_angles(radius, slot, half_angle, end_slot, end_half, outer_slot, outer_half):
    trans = transition(radius)
    far = transition(radius, 10.84, 17.8)
    return (
        slot + (end_slot - slot) * trans + (outer_slot - end_slot) * far,
        half_angle + (end_half - half_angle) * trans + (outer_half - end_half) * far,
    )


def native_curves(n, layout, power, twist):
    t = grid(n, 0.219)
    a, b = np.cos(t), np.sin(t)
    scale = (a**power + b**power) ** (1 / power)
    contours = []
    for (
        slot,
        center,
        width,
        half_angle,
        end_slot,
        end_half,
        outer_slot,
        outer_half,
    ) in layout:
        radius = center + width * a / scale
        axis, half = sector_angles(
            radius, slot, half_angle, end_slot, end_half, outer_slot, outer_half
        )
        contours.append(
            Boundary(
                radius
                * np.exp(
                    1j * (np.pi + axis + half * b / scale + channel_turn(radius, twist))
                )
            )
        )
    return contours


def dipole_frequency(order):
    # In the rotation character m=1 (mod 9), eliminate all sidebands and set
    # the remaining real row to zero. Reflection fixes this real scalar equation.
    m = 1 + DEGREE * np.arange(-order, order + 1)
    t = grid(1536)
    r = radial(np.exp(1j * t)).real
    angle = np.exp(1j * t[:, None] * m)
    left = angle.conj().T / len(t)
    other = m != 1

    def folded(k):
        factors = np.exp(abs(m) * np.log(k / 2) - special.gammaln(abs(m) + 1))
        basis = angle * (special.jv(abs(m), k * r[:, None]) / factors)
        matrix = left @ basis
        c = np.ones(len(m), complex)
        c[other] = linalg.solve(matrix[np.ix_(other, other)], -matrix[other, order])
        return (matrix @ c)[order].real

    return optimize.brentq(folded, 3.5, 4.1, xtol=3e-15)


def response(k, n, angles, layout, power, twist):
    curves = native_curves(n, layout, power, twist)
    direction = np.exp(1j * grid(1001, 0.347))
    return response_on_wall(k, angles, curves, radial(direction).real * direction, n)


def response_on_wall(k, angles, curves, wall, n):
    pos = np.concatenate([c.points for c in curves])
    matrix = np.block(
        [[matrix_block(c.points, d, k, c is d) for d in curves] for c in curves]
    )
    inc_dir = np.exp(-1j * angles)
    incoming = np.exp(1j * k * (pos[:, None] * inc_dir).real)
    density = linalg.solve(matrix, -incoming)
    theta = grid(1001, 0.347)
    direction = np.exp(1j * theta)
    guard = 1.84 / k * direction
    sample = np.r_[guard, wall]
    potential = np.column_stack([matrix_block(sample, c, k) for c in curves]) @ density
    field = np.exp(1j * k * (sample[:, None] * inc_dir).real) + potential
    bulk, trace = np.split(field, 2)
    guard_norm = np.sqrt(np.mean(abs(bulk) ** 2, axis=0))
    rms = np.sqrt(np.mean(abs(trace) ** 2, axis=0))
    singular = np.array([linalg.svdvals(np.array([u.real, u.imag])) for u in bulk.T])
    ratio = singular[:, 1] / singular[:, 0]
    qualified = (guard_norm > 0.05) & (ratio > 0.15)
    scores = np.where(qualified, rms / guard_norm, np.inf)
    if not qualified.any():
        scores = rms / guard_norm
    j = np.argmin(scores)
    return dict(
        nodes=n,
        qualified=int(qualified.sum()),
        angle=float(angles[j]),
        guard=float(guard_norm[j]),
        rank=float(ratio[j]),
        rms=float(rms[j]),
        relative=float(rms[j] / guard_norm[j]),
        largest_guard=float(max(guard_norm)),
    )


def loop_check(n, layout, power, twist):
    """Grid diagnostics of exterior paths and enclosed material preimages.

    The two parameter seams are identified. A compact loop on the grid gives
    a candidate contour to recheck continuously by a separate clearance test.
    """
    from scipy.ndimage import label

    nr, nt = n, 4 * n
    radii = np.exp(np.linspace(0, np.log(RAY_RADIUS * 1.04), nr))
    theta = grid(nt, 0.197)
    t = radii[:, None] * np.exp(1j * theta)
    z, g = t * radial(t), np.conj(radial(t) / t)
    blocked = obstruction(z, layout, power, twist) | obstruction(
        g, layout, power, twist
    )
    labels, count = label(~blocked)
    parents = list(range(count + 1))

    def rep(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    for a, b in zip(labels[:, 0], labels[:, -1]):
        if a and b:
            parents[rep(b)] = rep(a)
    mask = np.isin(
        labels, [i for i in range(1, count + 1) if rep(i) == rep(labels[0, 0])]
    )
    # Holes in the accessible cell mesh are candidate winding obstructions.
    islands, number = label(~mask)
    parents = list(range(number + 1))
    for a, b in zip(islands[:, 0], islands[:, -1]):
        if a and b:
            parents[rep(b)] = rep(a)
    outside = {rep(i) for i in islands[-1] if i}
    holes = {rep(i) for i in range(1, number + 1)} - outside
    result = []
    for key in sorted(holes):
        region = np.isin(islands, [i for i in range(1, number + 1) if rep(i) == key])
        if region.sum() > 3:
            ix, iy = np.nonzero(region)
            center = np.angle(np.exp(1j * theta[iy]).mean())
            result.append(
                (
                    int(region.sum()),
                    float(radii[ix].min()),
                    float(radii[ix].max()),
                    float(center),
                )
            )
    return sorted(result, reverse=True), float(radii[np.nonzero(mask)[0]].max())


def sectors(
    inner, outer, gap, openings, end_openings=None, final_openings=None, final_gap=None
):
    def ranges(gates, aperture):
        starts = np.asarray(gates)
        ends = np.r_[starts[1:], starts[0] + 2 * np.pi]
        return list(zip((starts + ends) / 2 - np.pi, (ends - starts) / 2 - aperture))

    middle = openings if end_openings is None else end_openings
    distant = middle if final_openings is None else final_openings
    return [
        (a, (inner + outer) / 2, (outer - inner) / 2, b, c, d, e, f)
        for (a, b), (c, d), (e, f) in zip(
            ranges(openings, gap),
            ranges(middle, gap),
            ranges(distant, gap if final_gap is None else final_gap),
        )
    ]


def protected_layout(inner, outer, gap):
    degree = np.pi / 180
    return sectors(
        inner,
        outer,
        gap,
        degree * np.array([24, 96]),
        degree * np.array([15, 105]),
        degree * np.array([15, 85]),
        0.052,
    )


def certify_protected():
    """Rational margins for the two sectors with inner radius 1.80 and outer 21."""
    from fractions import Fraction as F

    T, pi_lo, pi_hi = F(9, 5), F("3.14159"), F("3.14160")
    A, B = T**9 / 40, 1 + T**-9 / 40
    phase = F(".204")
    assert B / A < phase - phase**3 / 6
    delta = F(".30")
    assert 9 * delta + phase < pi_lo
    inner_bounds = ((A - B) / T, (A + B) / T)
    outer_bounds = (T * (A - B), T * (A + B))
    assert inner_bounds[0] > F("2.199") and inner_bounds[1] < F("3.311")
    assert outer_bounds[0] > F("7.125") and outer_bounds[1] < F("10.727")
    center, width = F("11.4"), F("9.6")
    for bounds, degrees in [(inner_bounds, 144), (outer_bounds, 135)]:
        radial_edge = max(abs((v - center) / width) for v in bounds)
        # The angular ratio increases with half-span, so the larger sector suffices.
        half = degrees * pi_hi / 180
        assert radial_edge**24 + ((half - delta) / (half - F(".21"))) ** 24 < 1
    # At 18 all points outside the sectors must lie within .06 radians of
    # a slot center. Distinct group translates have gaps of at least ten degrees.
    half = 145 * pi_hi / 180
    assert ((18 - center) / width) ** 24 + (
        (half - F(".06")) / (half - F(".052"))
    ) ** 24 < 1
    slots = (15, 85)
    for sign in [-1, 1]:
        for m in range(9):
            if sign == 1 and m == 0:
                continue
            assert all(
                abs((sign * a + 40 * m - b + 180) % 360 - 180) >= 10
                for a in slots
                for b in slots
            )
    assert F(".12") < pi_lo / 18
    print(
        "Certified both end barriers, zero component windings, and all 17 symmetry separations."
    )


def plot_geometry(path):
    import matplotlib.pyplot as plt

    layout = protected_layout(1.8, 21, 0.21)
    curves = native_curves(1800, layout, 24, 0)
    t = grid(1500)
    wall = radial(np.exp(1j * t)) * np.exp(1j * t)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.6), layout="constrained")
    for ax, lim, title in zip(
        axes, [22, 3.4], ["Two passages from infinity", "The resonant central insert"]
    ):
        for curve, color in zip(curves, ["#344c5b", "#536f7c"]):
            ax.fill(curve.points.real, curve.points.imag, color=color)
        ax.fill(wall.real, wall.imag, color="#78c4ad", edgecolor="#167c69", lw=1)
        ax.set(
            aspect="equal",
            xlim=(-lim, lim),
            ylim=(-lim, lim),
            xlabel="$x_1$",
            ylabel="$x_2$",
        )
        ax.set_title(title, loc="left", size=12)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nodes", nargs="+", type=int, default=[480, 720])
    p.add_argument("--gap", type=float, default=0.09)
    p.add_argument("--outer-slot", type=float, default=SLOTS[1])
    p.add_argument("--angles", type=int, default=45)
    p.add_argument("--topology", nargs="*", type=int, default=[])
    p.add_argument("--single", nargs=2, type=float, metavar=("INNER", "OUTER"))
    p.add_argument("--quarter", nargs=2, type=float, metavar=("INNER", "OUTER"))
    p.add_argument("--twist", type=float, default=0.0)
    p.add_argument("--flared", nargs=2, type=float, metavar=("INNER", "OUTER"))
    p.add_argument("--protected", nargs=2, type=float, metavar=("INNER", "OUTER"))
    p.add_argument("--certify", action="store_true")
    p.add_argument("--figure")
    a = p.parse_args()
    if a.certify:
        certify_protected()
    if a.figure:
        plot_geometry(a.figure)
    slots = [0, a.outer_slot]
    layout = [
        (slot, c, h, np.pi - a.gap, slot, np.pi - a.gap, slot, np.pi - a.gap)
        for slot, c, h in zip(slots, CENTERS, THICKNESS)
    ]
    power = 8
    if a.single or a.quarter or a.flared or a.protected:
        inner, outer = a.single or a.quarter or a.flared or a.protected
        if not 1.05 < inner < outer:
            p.error("the sector must lie outside the insertion")
        openings = [np.pi / 9] if a.single else [np.pi / 12, np.pi / 12 + np.pi / 2]
        if a.protected:
            layout = protected_layout(inner, outer, a.gap)
        elif a.flared:
            layout = sectors(
                inner, outer, a.gap, [0, 2 * np.pi / 5], [np.pi / 4, 3 * np.pi / 4]
            )
        else:
            layout = sectors(inner, outer, a.gap, openings)
        power = 24 if a.protected else 16
    for n in a.topology:
        holes, reached = loop_check(n, layout, power, a.twist)
        print(
            "accessible annulus grid, max radius, candidate holes",
            n,
            reached,
            len(holes),
            holes[:4],
            flush=True,
        )
    if a.nodes:
        freq = [dipole_frequency(order) for order in (4, 7, 10)]
        print("central eigenfrequency, sideband cutoffs 4,7,10", freq, flush=True)
        for n in a.nodes:
            print(
                response(freq[-1], n, grid(a.angles, 0.137), layout, power, a.twist),
                flush=True,
            )
