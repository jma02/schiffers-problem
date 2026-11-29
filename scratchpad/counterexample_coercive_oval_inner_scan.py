"""Direct single-wave scan of the protected coercive oval's two inner faces."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg
import counterexample_implicit_oval_passages as oval
from counterexample_combined_layer_check import Boundary, grid, matrix_block


def native(n, offset, mean, ripple, gap):
    t = grid(n, offset)
    u = np.cos(t)
    v = np.sin(t)
    d = (u**24 + v**24) ** (1 / 24)
    out = []
    for axis, center, width, half, mid, mh, outer, oh in oval.layout(coercive=True):
        r = center + width * u / d
        angle, span = oval.aperture_profile(r, axis, half, mid, mh, outer, oh)
        cut = 1 - oval.ring.transition(r, 2.0, 3.38)
        theta = np.pi + angle + (span + (0.21 - gap) * cut) * v / d
        R = r + cut * (mean + ripple * np.cos(10 * theta))
        out.append(Boundary(R * np.exp(1j * theta)))
    return out


def values(n, offset, shape, angle, k, nt=111, linear=0):
    curves = native(n, offset, *shape)
    pts = np.concatenate([x.points for x in curves])
    H = np.block(
        [[matrix_block(c.points, b, k, c is b) for b in curves] for c in curves]
    )
    direction = np.exp(-1j * angle)
    rho = linalg.solve(
        H, -np.exp(1j * k * (pts[:, None] * direction).real), check_finite=False
    )
    ray = grid(nt, offset + 0.214)
    e = np.exp(1j * ray)
    z = np.r_[oval.central_radius(ray, True, linear) * e, 1.84 / k * e]
    f = (
        np.exp(1j * k * (z[:, None] * direction).real)
        + np.column_stack([matrix_block(z, c, k) for c in curves]) @ rho
    )
    wall, guard = np.split(f, 2)
    rms = np.mean(abs(wall) ** 2, axis=0) ** 0.5
    peak = np.max(abs(wall), axis=0)
    E = np.mean(abs(guard) ** 2, axis=0)
    P = abs(np.mean(guard**2, axis=0))
    rank = np.sqrt(np.maximum(0, E - P) / (E + P))
    return np.array([angle, rms, peak, np.sqrt(E), rank, rms / np.sqrt(E)]).T


def menu(active):
    if active == "local":
        return [
            (d, b, 0.21)
            for d in (0.035, 0.05, 0.065, 0.08, 0.095)
            for b in (0.065, 0.09, 0.115, 0.14, 0.165)
        ]
    if active == "base":
        return [(0.0, 0.0, 0.21)]
    shapes = [
        (d, b, g)
        for g in (0.10, 0.21, 0.32)
        for d in (-0.14, -0.04, 0.06, 0.14)
        for b in (-0.12, 0.0, 0.12)
    ]
    return (
        [(0.0, 0.0, 0.21)]
        + shapes
        + [
            (d, b, g)
            for d in (-0.72, -0.52, -0.32)
            for b in (-0.04, 0.04)
            for g in (0.075, 0.21)
        ]
    )


def scan(a, k):
    store = []
    for sh in menu(a.family):
        fields = values(
            a.nodes[0],
            0.27,
            sh,
            grid(a.angles, 0.137),
            k,
            linear=10000 if a.mixed else 0,
        )
        good = (fields[:, 3] > a.guard) & (fields[:, 4] > a.rank)
        if not np.any(good):
            continue
        sel = fields[good]
        j = np.argmin(sel[:, 5])
        s = sel[j]
        row = dict(
            shape=list(sh),
            angle=s[0],
            rms=s[1],
            peak=s[2],
            guard=s[3],
            rank=s[4],
            relative=s[5],
        )
        store.append(row)
        if len(store) == 1 or s[5] <= min(x["relative"] for x in store):
            print("best so far", row, flush=True)
    store.sort(key=lambda r: r["relative"])
    a.output.write_text(json.dumps(store, indent=2) + "\n")
    print("best", store[:4], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nodes", nargs="+", type=int, default=[432])
    p.add_argument("--angles", type=int, default=96)
    p.add_argument("--guard", type=float, default=0.5)
    p.add_argument("--rank", type=float, default=0.18)
    p.add_argument("--family", default="scan")
    p.add_argument("--output", type=Path)
    p.add_argument("--check", type=Path)
    p.add_argument("--index", type=int, default=0)
    p.add_argument("--mixed", action="store_true")
    a = p.parse_args()
    k = oval.eigenfrequency(10, True, 10000 if a.mixed else 0)
    if a.check:
        row = json.loads(a.check.read_text())[a.index]
        print("geometry and frequency", row["shape"], k, flush=True)
        for j, n in enumerate(a.nodes):
            print(
                "heldout, angle rms peak guard rank relative",
                n,
                values(
                    n,
                    0.381 + 0.131 * j,
                    row["shape"],
                    np.array([row["angle"]]),
                    k,
                    823 + 22 * j,
                    10000 if a.mixed else 0,
                )[0],
                flush=True,
            )
    else:
        scan(a, k)
