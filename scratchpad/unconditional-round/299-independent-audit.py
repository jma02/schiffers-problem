"""Audit the 2.30 contact geometry, coefficient initialization and physical replay."""

import argparse
import csv
import sys
from bisect import bisect_right
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from inspect import signature
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
base = import_module("295-independent-audit")
release = import_module("296-fitted-walls")
axial = import_module("288-axial-caps")
radius = F(23, 10)
left, right = F(-37763, 8192), F(50063, 8192)


class Geometry(base.Geometry):
    def __init__(self):
        original = base.Geometry()
        self.wide = original.wide
        self.upper = original.upper
        self.crossings = original.crossings
        assert left == -axial.axial.SIDE_CAP[-1] - F(1, 64)
        assert right == axial.axial.SIDE_CAP[1] + F(13, 32)
        assert (base.LEFT - left, right - base.RIGHT) == (F(1, 64), F(3, 64))
        self.cuts = [left, *original.cuts, right]
        assert len(self.cuts) == 109 and self.cuts == release.curve.cuts()
        knots = sorted(
            {
                left,
                right,
                *base.old.KNOTS,
                base.RIGHT,
                F(-35, 8),
                F(-17, 4),
                F(-4),
                F(-15, 4),
                F(-7, 2),
                F(11, 2),
            }
        )
        height, slope, *changes = (
            F(c, 8192) for c in base.source("296-coefficients.json")
        )
        assert set(knots) <= set(self.cuts)
        assert len(changes) == len(knots) - 1
        # Extend the actual end polynomials using their interior curvature.
        y, s, _ = original.at(0, left)
        y += height
        s += slope
        self.panels = []
        for a, b in pairwise(self.cuts):
            mid = (a + b) / 2
            j = max(
                0, min(len(original.panels) - 1, bisect_right(original.cuts, mid) - 1)
            )
            q = original.panels[j][3] + changes[bisect_right(knots, mid) - 1]
            self.panels.append((a, y, s, q))
            y, s = y + s * (b - a) + q * (b - a) ** 2 / 2, s + q * (b - a)
        self.end_curvatures = (self.panels[0][3], self.panels[-1][3])
        # The screen uses Cartesian x, including negative abscissas on the rear.
        assert self.cuts[1] == base.LEFT and self.cuts[-2] == base.RIGHT
        for i, t, prior in [(0, base.LEFT, 0), (-1, base.RIGHT, -1)]:
            assert release.curve.base_graph(t)[:2] == original.at(prior, t)[:2]
            assert (
                release.curve.base_graph(
                    (self.cuts[0] + t) / 2 if not i else (t + self.cuts[-1]) / 2
                )[2]
                == original.panels[prior][3]
            )

    def check_curve(self):
        facets = [(-1, 0, -left), (1, 0, right), *self.wide]
        distances = []
        signed = []
        for i, (a, b) in enumerate(pairwise(self.cuts)):
            q = self.panels[i][3]
            assert q <= 0
            for t in (a, (3 * a + b) / 4, (a + b) / 2, (a + 3 * b) / 4, b):
                actual = release.curve.graph(t)
                y, s, c = self.at(i, t)
                assert actual[:2] == (y, s) and (t in (a, b) or actual[2] == c)
            if min(self.at(i, t)[0] for t in (a, b)) < 0:
                signed.append(i)
                assert min(self.at(i, t)[1] for t in (a, b)) > 0
                assert (self.at(i, b)[0] < 0) == (i < 3)
            if i + 1 < len(self.panels):
                assert self.at(i, b)[:2] == self.at(i + 1, b)[:2]
            ends = [a, b] + ([F(0)] if a < 0 < b else [])
            intercept = min(self.at(i, t)[0] - t * self.at(i, t)[1] for t in ends)
            slope2 = max(self.at(i, t)[1] ** 2 for t in (a, b))
            assert intercept > 0 and intercept**2 > radius**2 * (1 + slope2)
            distances.append(intercept**2 / (1 + slope2))
        assert signed == [0, 1, 2, 3]
        grid = set(self.cuts) | {
            F(i, 8) for i in range(-40, 56) if left < F(i, 8) < right
        }
        for t in sorted(grid):
            i = min(len(self.panels) - 1, bisect_right(self.cuts, t) - 1)
            y, s, _ = self.at(i, t)
            facets.append((-s, 1, y - s * t))
        assert facets == list(release.curve.facets())
        assert all(c > 0 and c * c > radius**2 * (u * u + v * v) for u, v, c in facets)
        # Symmetry gives the same horizontal projection as the axial slice.
        assert max(F(c) / u for u, v, c in facets if u < 0) == F(
            -3675563622489, 837290868736
        )
        return min(distances), facets


BANKS = {
    "fitted": "296-fitted-rows.json",
    "rear": "298-rear-rows.json",
    "high": "298-fringe-rows.json",
    "center": "296-center-rows.json",
}


def expected_rows(panel, method):
    if method == "tail":
        assert panel == 31
        method = "center"
    rows = base.source(BANKS[method])[str(panel)]
    return [tuple(F(v, 8) for v in row) for row in rows]


class Dispatch:
    curve = release.curve

    @staticmethod
    def verify(piece, method):
        rear = release.curve.wall.rear
        original = rear.run

        def delivered(panel, j, n, widen, max_depth=15):
            assert max_depth == (23 if method in ("center", "tail") else 15)
            tail = import_module("301-forward-tail")
            assert (rear.front.prepare is tail.prepare) == (method == "tail")
            return original(panel, j, n, widen)

        with patch.object(rear, "run", delivered):
            return release.verify(piece, method)


def check_energy():
    values = release.pair.lib.m.w.trace.bessel_rows(radius, 24)
    assert all(jl > 0 for (jl, _), _ in values)
    assert values[-1][1][1] < values[-2][1][0] < 0 and 48 / radius > 2
    s_max = max(yh / (jl if yh >= 0 else jh) for (jl, jh), (_, yh) in values[1:])
    s_upper = F((2**40 * s_max).__ceil__(), 2**40)
    assert s_upper == F(106468681343, 1099511627776)
    # J_n>0 by its alternating series and Y_n<0 by recurrence beyond order 24.
    # Both diagonal entries grow when s falls from this upper bound.
    for method, filename in BANKS.items():
        for panel in base.source(filename):
            for l, e, _ in expected_rows(int(panel), method):
                lam, eta = l / 32, e / 256
                a = lam - (1 + eta) * s_upper
                b = lam - (1 - eta) * s_upper
                assert 0 <= eta < 1 and a > 0 and a * b - eta**2 > F(1, 625)


def check_initialization(geometry):
    pair = release.pair
    historical = import_module("237-native-radius")
    assert release.historical_graph is historical.graph
    assert release.initialize is pair.setup.__wrapped__
    initialize = release.initialize
    observed = []

    def record_historical():
        assert pair.spline.graph is release.historical_graph
        initialize()
        assert pair.spline.graph is release.historical_graph
        observed.append(pair.A)

    for i in (0, 53, 107):

        def delivered(panel, j, n, widen, i=i):
            assert (panel, j, n) == (i, 0, 1) and widen == F(69, 64)
            assert release.curve.wall.rear.A == radius
            pair.A = release.curve.wall.rear.A
            assert pair.spline.graph is release.curve.graph
            pair.setup.cache_clear()
            pair.setup()
            assert pair.spline.graph is release.curve.graph and pair.A == radius
            assert pair.w.wall.ORDER == 24
            a, b = geometry.cuts[i : i + 2]
            t = (a + b) / 2
            assert pair.spline.graph(t) == geometry.at(i, t)
            if i == 0:
                y = geometry.at(i, t)[0]
                assert y < 0
                pair.location.cache_clear()
                neg = pair.location(t, t, F(0), F(0))
                pos = pair.location(t, t, -2 * y, -2 * y)
                # Pressure in cosine modes is even in y, and in sine modes odd.
                for k, sign in ((0, 1), (1, -1)):
                    for field in ("re", "im"):
                        first = getattr(neg[k][0], field)
                        reflected = getattr(pos[k][0], field) * sign
                        assert (first.lo <= reflected.hi).all() and (
                            first.hi >= reflected.lo
                        ).all()
                sine = neg[1][0].re
                assert sine.lo[1] > 0 or sine.hi[1] < 0
            return True

        with (
            patch.object(release, "initialize", record_historical),
            patch.object(release.curve.wall.rear, "run", delivered),
        ):
            assert release.verify((i, 0, 1), "fitted") is True
    assert observed == [radius] * 3


def records(path):
    with path.open() as f:
        return [tuple(r.values()) for r in csv.DictReader(f, delimiter="\t")]


def check_manifest(path, geometry, jobs, transcript):
    rows = records(path)
    intervals = defaultdict(list)
    expected = {}
    methods = Counter()
    counts = Counter()
    assert signature(release.curve.wall.rear.run).parameters["max_depth"].default == 15
    with patch.multiple(
        base, RADIUS=radius, release=Dispatch, expected_rows=expected_rows
    ):
        for raw in rows:
            assert len(raw) == 10
            p, j, n = map(int, raw[:3])
            x, z, top = map(F, raw[3:6])
            spatial, curve, nodes = map(int, raw[6:9])
            method = raw[9]
            assert 0 <= p < 108 and spatial > 0 and nodes >= curve > 0
            key = (p, j, n, method)
            assert key not in expected
            expected[key] = (*key[:3], x, z, top, spatial, curve, nodes)
            geometry.check_box(p, j, n, x, z, top)
            base.check_routing(geometry, *key)
            intervals[p].append((F(j, n), F(j + 1, n)))
            methods[method] += 1
            counts.update(spatial=spatial, curvature=curve, projective=nodes)
    assert set(intervals) == set(range(108))
    for units in intervals.values():
        ordered = sorted(units)
        assert (
            ordered[0][0] == 0
            and ordered[-1][1] == 1
            and all(a[1] == b[0] for a, b in pairwise(ordered))
        )
    report = sys.stderr if jobs else sys.stdout
    print(
        len(rows),
        "rectangles on 108 panels;",
        dict(methods),
        dict(counts),
        file=report,
        flush=True,
    )
    if transcript:
        actual = {}
        for line in transcript.read_text().splitlines():
            words = line.split("\t")
            assert len(words) == 10
            value = (*map(int, words[:3]), *map(F, words[3:6]), *map(int, words[6:9]))
            key = (*value[:3], words[-1])
            assert key not in actual
            actual[key] = value
        assert actual == expected
        print("The full outward replay matches every field.", file=report)
    if jobs:
        with ProcessPoolExecutor(jobs) as pool:
            work = {
                pool.submit(release.verify, key[:3], key[3]): key for key in expected
            }
            for f in as_completed(work):
                key = work[f]
                row = f.result()
                assert row == expected[key]
                print(*row, key[-1], sep="\t", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--geometry-only", action="store_true")
    p.add_argument("--spectrum", action="store_true")
    p.add_argument("--manifest", type=Path, default=directory / "296-fitted-replay.tsv")
    p.add_argument("--transcript", type=Path)
    p.add_argument("--replay-jobs", type=int, default=0)
    args = p.parse_args()
    geom = Geometry()
    distance, facets = geom.check_curve()
    check_initialization(geom)
    check_energy()
    report = sys.stderr if args.replay_jobs else sys.stdout
    print(
        "108 panels; end curvatures",
        geom.end_curvatures,
        "squared tangent clearance",
        float(distance),
        file=report,
        flush=True,
    )
    if args.spectrum:
        counts, cells = release.curve.wall.guard.roof.poly.spectrum.count(
            facets, F(1, 32), F(4097, 4096)
        )
        assert (counts, cells) == ([2, 0], 29829)
        print("Reconstructed polygon:", counts, cells, file=report, flush=True)
    if not args.geometry_only:
        check_manifest(args.manifest, geom, args.replay_jobs, args.transcript)


if __name__ == "__main__":
    main()
