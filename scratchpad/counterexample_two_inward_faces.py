"""Keep the earlier driven chamber and move two short pieces over its free endpoints."""

import argparse
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from scipy import optimize, stats
from counterexample_combined_layer_check import Boundary, grid
from counterexample_expanding_sectors import Trial
from counterexample_product_gap_control import native_boundaries

BASE = Path(__file__).with_name("counterexample_asymmetric_native_choice.json")
ANGLE = 0.7320740137339941
CENTERS = np.deg2rad([33.4, -63.6])
LOW = np.array([0.111, 0.082, 0.115, 0.115])
HIGH = np.array([0.161, 0.137, 0.36, 0.36])


def smooth(x):
    p = np.clip(x, 0, 1)
    return p**4 * (35 - 84 * p + 70 * p * p - 20 * p**3)


def displaced(z, parameters):
    rad = abs(z)
    shift = np.zeros(rad.shape)
    for h, w, center in zip(parameters[:2], parameters[2:], CENTERS):
        gap = abs(np.angle(z * np.exp(-1j * center)))
        shift += h * (1 - smooth((gap - 0.016) / (w - 0.016)))
    return z * (1 - shift * (1 - smooth((rad - 1.94) / 0.035)) / rad)


@lru_cache(maxsize=3)
def dense(n, controls=()):
    rec = json.loads(BASE.read_text())
    for idx, value in zip((0, 1, 7, 13, 14), controls):
        rec["x"][idx] += value
    return [b.points for b in native_boundaries(rec, n, 0, balanced=True)]


def bodies(n, parameters, ripple, offset):
    count = max(16384, 16 * n)
    contours = []
    for reference in dense(count, tuple(parameters[4:])):
        z = displaced(reference, parameters)
        step = np.roll(z, -1) - z
        lengths = abs(step)
        # Give both the inner faces and their rapid changes of curvature extra nodes.
        polar = abs(z)
        turn = abs(np.angle(step / np.roll(step, 1)))
        weight = (
            lengths * (1 + 5 * np.exp(-(((polar - 2.1) / 1.45) ** 4)))
            + 1.5 * turn
            + 0.25 / count
        )
        cumulative = np.r_[0, np.cumsum(weight)]
        indexes = np.interp(
            (np.arange(n) + offset) / n * cumulative[-1],
            cumulative,
            np.arange(count + 1),
        )
        left = np.minimum(indexes.astype(int), count - 1)
        zgrid = z[left] + (indexes - left) * step[left]
        contours.append(Boundary(zgrid))
    return contours


def certify(record):
    from counterexample_exponential_end_access import (
        endpoint_box,
        in_material,
        native_record,
        num,
        iv,
        deg,
    )

    host = native_record(BASE.name)
    p = list(map(lambda x: num(str(x)), record["parameters"]))
    if len(p) > 4:
        degree, coefficients, inner = host
        coefficients = coefficients.copy()
        for ix, v in zip((0, 1, 7, 13, 14), p[4:]):
            coefficients[ix] += v
        host = degree, coefficients, inner
    for j in range(4):
        z, _ = endpoint_box(j, orientation=[".7319", ".7322"], scale=[".995", ".997"])
        theta = iv.atan2(z.imag, z.real)
        rad = abs(z)
        if j in (0, 3):
            idx = 0 if j == 0 else 1
            center = num("33.4" if j == 0 else "-63.6") * deg
            assert abs(theta - center) < num(".016")
            oldrad = rad + p[idx]
            assert oldrad < num("1.94") and oldrad > num("1.858")
            source = z * (1 + p[idx] / rad)
        else:
            assert rad > num("1.975")
            source = z
        assert in_material(source, host)
        print(
            "endpoint",
            j,
            "enclosed within the original material at pullback radius",
            float(abs(source).a),
            float(abs(source).b),
            flush=True,
        )
    assert max(p[:2]) < num(".17") and sum(p[2:4]) < num("97") * deg


def make_trial(n, offset=0.291):
    return Trial(n, 0.01, offset, bodies, json.loads(BASE.read_text())["k"], ANGLE)


def search(path, n):
    coarse = make_trial(n)
    incident = np.r_[grid(32, 0.139), np.linspace(3.95, 4.17, 17)]
    cases = []
    sample = stats.qmc.Halton(4, scramble=True, seed=23).random(18)
    for u in np.vstack([np.zeros(4), 0.5 * np.ones(4), sample]):
        par = LOW + (HIGH - LOW) * u
        data = coarse.solve(par, incident)
        score = np.where((data[:, 2] > 0.6) & (data[:, 3] > 0.17), data[:, 0], np.inf)
        if not np.any(np.isfinite(score)):
            continue
        i = score.argmin()
        cases.append((score[i], par, incident[i]))
    fine = make_trial(max(600, n), 0.419)
    result = None
    for _, param, angle in sorted(cases, key=lambda row: row[0])[:4]:
        angles = angle + np.linspace(-0.07, 0.07, 17)
        data = fine.solve(param, angles)
        score = np.where((data[:, 2] > 0.56) & (data[:, 3] > 0.165), data[:, 0], np.inf)
        i = score.argmin()
        if np.isfinite(score[i]) and (result is None or score[i] < result[0]):
            result = (score[i], param, angles[i], data[i])
    if result is None:
        raise RuntimeError("No proposal passed the independent illumination test.")
    _, param, angle, data = result
    rec = dict(parameters=param.tolist(), incidence=angle, training=data.tolist())
    path.write_text(json.dumps(rec, indent=2) + "\n")
    print(rec, flush=True)


def refine(record, path, n, steps):
    tr = make_trial(n, 0.369)
    p = np.asarray(record["parameters"])
    q = np.r_[
        p[4:] if len(p) > 4 else np.zeros(5),
        record["incidence"] if len(p) > 4 else 3.86,
    ]

    def residual(x):
        return tr.solve(np.r_[p[:4], x[:5]], x[[-1]], complex_loss=True)

    low = np.r_[-0.20, -0.20, -0.20, -0.13, -0.060, 3.2]
    high = np.r_[0.20, 0.20, 0.20, 0.13, 0.060, 4.6]

    def jacobian(x):
        ref = residual(x)
        step = 0.000065
        return np.column_stack(
            [(residual(x + step * unit) - ref) / step for unit in np.eye(len(x))]
        )

    ans = optimize.least_squares(
        residual,
        q,
        jac=jacobian,
        bounds=(low, high),
        max_nfev=steps,
        x_scale=[0.09, 0.09, 0.09, 0.06, 0.035, 0.23],
        ftol=1e-9,
    )
    params = np.r_[p[:4], ans.x[:5]]
    out = dict(
        parameters=params.tolist(),
        incidence=ans.x[-1],
        training_nodes=n,
        training=tr.solve(params, ans.x[[-1]])[0].tolist(),
    )
    path.write_text(json.dumps(out, indent=2) + "\n")
    print("direct fit", out, flush=True)


def figure(path, record):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from counterexample_exponential_end_access import endpoint_box

    params = np.asarray(record["parameters"])
    old = dense(24576, tuple(params[4:]))
    revised = [displaced(z, params) for z in old]
    tr = make_trial(160)
    insert = tr.wall(grid(780))
    end = []
    for j in range(4):
        z, _ = endpoint_box(j, orientation=str(ANGLE), scale=str(abs(tr.transform)))
        end.append(complex(float(z.real.mid), float(z.imag.mid)))
    end = np.asarray(end)
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.3))
    for ax in axes:
        for z in revised:
            ax.fill(z.real, z.imag, color="#496776", zorder=1)
        ax.fill(
            insert.real, insert.imag, color="#eab163", ec="#925a1e", lw=0.8, zorder=2
        )
        ax.scatter(end.real, end.imag, s=49, marker="x", c="#9d1335", lw=2, zorder=5)
        ax.set_aspect("equal")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel("$x_1$")
        ax.set_ylabel("$x_2$")
    axes[0].set(xlim=(-2.4, 2.4), ylim=(-2.4, 2.4), title="The central chamber")
    q = end[0]
    for z in old:
        axes[1].plot(z.real, z.imag, ls="--", color="#f3937f", lw=1.7, zorder=3)
    axes[1].set(
        xlim=(q.real - 0.22, q.real + 0.22),
        ylim=(q.imag - 0.22, q.imag + 0.22),
        title="Material moved over one endpoint",
    )
    from matplotlib import ticker

    axes[1].xaxis.set_major_locator(ticker.MaxNLocator(4))
    axes[1].yaxis.set_major_locator(ticker.MaxNLocator(4))
    fig.legend(
        handles=[
            Patch(color="#496776", label="Native material"),
            Patch(color="#eab163", label="Optional insert"),
            Line2D(
                [],
                [],
                ls="none",
                marker="x",
                color="#9d1335",
                label="Projected endpoint",
            ),
            Line2D([], [], ls="--", color="#d76c55", label="Original face"),
        ],
        loc="lower center",
        ncol=4,
        frameon=False,
        fontsize=8,
    )
    fig.tight_layout(rect=(0, 0.11, 1, 1))
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--record",
        type=Path,
        default=Path(__file__).with_name("counterexample_two_inward_faces.json"),
    )
    p.add_argument("--search", action="store_true")
    p.add_argument("--refine", type=Path)
    p.add_argument("--steps", type=int, default=16)
    p.add_argument("--design-nodes", type=int, default=340)
    p.add_argument("--certify", action="store_true")
    p.add_argument("--figure", type=Path)
    p.add_argument("--nodes", type=int, nargs="*", default=[])
    args = p.parse_args()
    if args.search:
        search(args.record, args.design_nodes)
    rec = json.loads(args.record.read_text())
    if args.refine:
        refine(rec, args.refine, args.design_nodes, args.steps)
        rec = json.loads(args.refine.read_text())
    if args.certify:
        certify(rec)
    if args.figure:
        figure(args.figure, rec)
    for j, n in enumerate(args.nodes):
        tr = make_trial(n, 0.337 + 0.152 * j)
        print(tr.direct_check(rec["parameters"], rec["incidence"]), flush=True)
