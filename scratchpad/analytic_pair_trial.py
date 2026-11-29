"""Two analytic surrounding walls with the asymmetric insert and one traveling wave."""

import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from counterexample_combined_layer_check import Boundary, grid
from counterexample_expanding_sectors import Trial
from counterexample_two_inward_faces import ANGLE, BASE, bodies

HERE = Path(__file__).parent
REFERENCE = HERE / "counterexample_two_inward_faces_fitted.json"
COEFFICIENTS = HERE / "analytic_pair_trial_coefficients.json"
INCIDENCE_INDEX = 247
DEGREE = 128
DENOMINATOR = 10**10


def regenerate():
    parameters = np.array(json.loads(REFERENCE.read_text())["parameters"])
    raw = bodies(2048, parameters, 0.01, 0)
    m = np.arange(-DEGREE, DEGREE + 1)
    filt = np.exp(-0.5 * (0.022 * m) ** 2)
    values = []
    for curve in raw:
        c = (np.fft.fft(curve.points) / len(curve.points))[m] * filt
        values.append(
            np.rint(DENOMINATOR * np.column_stack((c.real, c.imag)))
            .astype(int)
            .tolist()
        )
    COEFFICIENTS.write_text(json.dumps(values, separators=(",", ":")) + "\n")


@lru_cache(maxsize=1)
def coefficients():
    a = np.array(json.loads(COEFFICIENTS.read_text())) / DENOMINATOR
    return a[:, :, 0] + 1j * a[:, :, 1]


def samples(c, n, offset=0, derivative=0):
    m = np.arange(-DEGREE, DEGREE + 1)
    f = np.zeros(n, dtype=complex)
    f[m] = c * np.exp(2j * np.pi * offset * m / n) * (1j * m) ** derivative
    return np.fft.ifft(f) * n


def native(n, parameters, ripple, offset):
    # The shear is an entire real-analytic plane diffeomorphism with explicit inverse.
    walls = []
    for c in coefficients():
        z = samples(c, n, offset)
        walls.append(Boundary(z + 0.012 * np.sin(4 * z.imag)))
    return walls


def velocity_error(acceleration, jerk, fourth_bound, t):
    err = 1e-7
    return err + t * (
        abs(acceleration) + err + t * ((abs(jerk) + err) / 2 + t * fourth_bound / 6)
    )


def geometry():
    # Use interval-enclosed roots of unity for a direct, independently evaluated
    # Fourier series. The geometry check has no dependence on scattering nodes.
    from collections import defaultdict
    from itertools import product

    from mpmath import iv

    iv.dps = 35
    n = 8192
    roots = []
    for j in range(n):
        angle = 2 * iv.pi * j / n
        root = []
        for f in (iv.cos, iv.sin):
            v = f(angle)
            x = float(v.mid)
            assert abs(v - iv.mpf(x)) < iv.mpf("1e-15")
            root.append(x)
        roots.append(complex(*root))
    m = np.arange(-DEGREE, DEGREE + 1)
    table = np.array(roots)[(np.arange(n)[:, None] * m) % n]
    h = 6.284 / n  # strict upper bound on 2 pi / n
    fixed = 10**8
    raster_step = fixed // 4
    occupied = []
    midpoint_polygons = []
    cell_radii = []
    for c in coefficients():
        # For each q <= 3, the absolute coefficient sum is < 50000.
        # Root enclosure and the binary64 dot-product error (at most 2200
        # elementary roundings per component, unit roundoff 2^-53) together
        # give error < 2e-8 in each complex sample; use 1e-7 throughout.
        assert max(np.sum(abs(c) * abs(m) ** q) for q in range(4)) < 50000
        z, v, a, jerk = [table @ (c * (1j * m) ** q) for q in range(4)]
        err = 1e-7
        M4 = np.ceil(np.sum(abs(c) * m.astype(float) ** 4)) + 1
        speed = abs(v)

        # A disk encloses each entire parameter cell, including rounded center.
        t = h / 2
        r = np.ceil(
            fixed
            * (
                3 * err
                + t
                * (
                    speed
                    + err
                    + t
                    * ((abs(a) + err) / 2 + t * ((abs(jerk) + err) / 6 + t * M4 / 24))
                )
            )
        ).astype(int)
        centers = np.rint(fixed * np.column_stack((z.real, z.imag))).astype(int)
        centers = [tuple(map(int, q)) for q in centers]
        radii = list(map(int, r))
        width = 2 * max(radii) + 1
        bins = defaultdict(list)
        region = set()
        margin = min(speed - velocity_error(a, jerk, M4, t))
        for i, ((x, y), ri) in enumerate(zip(centers, radii)):
            gx, gy = x // width, y // width
            for dx, dy in product((-1, 0, 1), repeat=2):
                for j in bins.get((gx + dx, gy + dy), ()):
                    bx, by = centers[j]
                    if (x - bx) ** 2 + (y - by) ** 2 <= (ri + radii[j]) ** 2:
                        d = min(i - j, n - i + j)
                        margin = min(
                            margin,
                            speed[i] - velocity_error(a[i], jerk[i], M4, (d + 0.5) * h),
                        )
            bins[gx, gy].append(i)
            # This enlarged raster also contains the straight-line homotopy
            # to the center polygon, since successive cells meet and 3 rmax<0.05.
            pad = ri + fixed // 20
            for u in range((x - pad) // raster_step, (x + pad) // raster_step + 1):
                for w in range((y - pad) // raster_step, (y + pad) // raster_step + 1):
                    region.add((u, w))
            assert x * x + y * y > (int(1.62 * fixed) + pad) ** 2
        assert max(radii) / fixed < 0.016 and margin > 0.001
        occupied.append(region)
        midpoint_polygons.append(centers)
        cell_radii.append(radii)
        print(
            "pre-shear tangent margin and largest enclosure radius",
            margin,
            max(radii) / fixed,
        )
    assert occupied[0].isdisjoint(occupied[1])

    def winding(poly, mark):
        out = 0
        for (ax, ay), (bx, by) in zip(poly, poly[1:] + poly[:1]):
            ax, ay, bx, by = ax - mark[0], ay - mark[1], bx - mark[0], by - mark[1]
            det = ax * by - ay * bx
            out += int(ay <= 0 < by and det > 0) - int(by <= 0 < ay and det < 0)
        return out

    for j, poly in enumerate(midpoint_polygons):
        assert winding(poly, (0, 0)) == winding(poly, midpoint_polygons[1 - j][0]) == 0
        area2 = sum(x * v - y * u for (x, y), (u, v) in zip(poly, poly[1:] + poly[:1]))
        # Exact signed area of the Fourier curve is pi sum m |c_m|^2.
        # The input numerator integers are reconstructed exactly below.
        ints = json.loads(COEFFICIENTS.read_text())[j]
        assert sum(int(k) * (a * a + b * b) for k, (a, b) in zip(m, ints)) > 0
        assert area2 > 0
    from counterexample_exponential_end_access import endpoint_box, num

    for j in range(4):
        z, _ = endpoint_box(j, orientation=[".7319", ".7322"], scale=[".995", ".997"])
        x = z.real - num(".012") * iv.sin(4 * z.imag)
        y = z.imag
        mark = (round(fixed * float(x.mid)), round(fixed * float(y.mid)))
        assert abs(x - num(mark[0]) / fixed) + abs(y - num(mark[1]) / fixed) < num(
            ".011"
        )
        for idx, (poly, radii) in enumerate(zip(midpoint_polygons, cell_radii)):
            for v, ((cx, cy), r) in enumerate(zip(poly, radii)):
                # The true arc and the chord up to the next center lie in
                # this ball, since the two neighboring cell disks intersect.
                rad = r + 2 * radii[(v + 1) % n] + 11 * fixed // 1000
                assert (cx - mark[0]) ** 2 + (cy - mark[1]) ** 2 > rad * rad
            assert winding(poly, mark) == int(idx == (0 if j == 0 else 1))
        print("finite end in material", j, "owner", 0 if j == 0 else 1)
    print(
        "Disjoint positive analytic Jordan owners exclude the disk of radius 1.608 after shear."
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--regenerate", action="store_true")
    p.add_argument("--geometry", action="store_true")
    p.add_argument("--nodes", nargs="*", type=int, default=[])
    p.add_argument(
        "--scan",
        action="store_true",
        help="reproduce the one-angle selection on 384 directions",
    )
    a = p.parse_args()
    if a.regenerate:
        regenerate()
    alpha = grid(384, 0.31)[INCIDENCE_INDEX]
    k = json.loads(BASE.read_text())["k"]
    if a.geometry:
        geometry()
    if a.scan:
        trial = Trial(800, 0.01, 0.279, native, k, ANGLE)
        data = trial.solve(None, grid(384, 0.31))
        mask = (data[:, 2] > 0.61) & (data[:, 3] > 0.155)
        idx = int(np.argmin(np.where(mask, data[:, 0], np.inf)))
        print("best index and angle", idx, grid(384, 0.31)[idx])
        assert idx == INCIDENCE_INDEX
    for j, n in enumerate(a.nodes):
        if n <= 2 * DEGREE or n % 2:
            raise ValueError(
                "Require an even mesh larger than twice the trigonometric degree."
            )
        trial = Trial(n, 0.01, 0.169 + 0.127 * j, native, k, ANGLE)
        print(json.dumps(trial.direct_check(None, alpha)), flush=True)


if __name__ == "__main__":
    main()
