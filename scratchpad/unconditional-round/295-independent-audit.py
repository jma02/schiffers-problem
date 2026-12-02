"""Rebuild the 2.295 geometry and check the multiplier arrays delivered to the solver."""

import argparse
import csv
import json
import sys
from bisect import bisect_right
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import combinations, pairwise
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
release = import_module("291-fitted-walls")
roof = import_module("223-curved-refinement")
inward = import_module("271-inward-curve")
forward = import_module("279-forward-curve")
rear = import_module("280-rear-curve")
old = import_module("287-fitted-curve")
axial = import_module("255-axial-caps")
RADIUS = F(459, 200)
LEFT, OLD_RIGHT, RIGHT = F(-37635, 8192), F(49295, 8192), F(49679, 8192)
SHIFT = F(1, 8)


@cache
def source(name):
    return json.loads((directory / name).read_text())


def segments(nodes, curvatures):
    return [(x, z, q) for (x, z), q in zip(pairwise(nodes), curvatures, strict=True)]


class Geometry:
    def __init__(self):
        data = source("237-spline.json")
        base = [F(v, 32768) for v in data["second_derivatives"]]
        nodes = [v + SHIFT for v in roof.NODES]
        assert len(nodes) == len(base) + 1
        heights = source("291-coefficients.json")
        intercept, slope, *curvatures = [F(v, 8192) for v in heights]
        # The compact 280 correction has zero terminal height and slope, so it
        # can be integrated alongside the 279 correction across x=1/2.
        assert sum((b - a) * q for a, b, q in segments(rear.KNOTS, rear.SECOND)) == 0
        assert (
            sum(
                (b - a) * (F(1, 2) - (a + b) / 2) * q
                for a, b, q in segments(rear.KNOTS, rear.SECOND)
            )
            == 0
        )
        assert min(forward.NODES) == F(1, 2) > max(rear.KNOTS)
        terms = [
            *inward.PIECES,
            *segments(rear.KNOTS, rear.SECOND),
            *segments(forward.NODES, forward.SECOND),
            *segments(old.KNOTS, old.SECOND),
            *segments((*old.KNOTS, RIGHT), curvatures),
        ]
        tail = [
            (F(19, 4) + SHIFT, -F(1, 8)),
            (F(43, 8) + SHIFT, -F(1, 4)),
            (F(179, 32) + SHIFT, F(-1)),
        ]
        original_right = F(46735, 8192)
        physical_cuts = {
            LEFT,
            -F(579, 128),
            F(719, 128),
            original_right,
            *roof.NODES,
            *(F(j, 8) for j in range(-40, 48) if LEFT < F(j, 8) < F(719, 128)),
        }
        knots = {
            LEFT,
            RIGHT,
            *(v + SHIFT for v in physical_cuts),
            *nodes,
            *(v for a, b, _ in terms for v in (a, b)),
            *(x for x, _ in tail),
            *(original_right + SHIFT + F(j, 16) for j in range(1, 5)),
        }
        self.cuts = sorted(v for v in knots if LEFT <= v <= RIGHT)
        assert len(self.cuts) == 107 and self.cuts[-2] == OLD_RIGHT
        assert LEFT < nodes[0] and min(a for a, _, _ in terms) == LEFT
        dx = LEFT - nodes[0]
        y = (
            F(data["initial_height"], 32768)
            + F(data["initial_slope"], 32768) * dx
            + base[0] * dx**2 / 2
            + intercept
        )
        s = F(data["initial_slope"], 32768) + base[0] * dx + slope
        self.panels = []
        for l, r in pairwise(self.cuts):
            x = (l + r) / 2
            i = min(len(base) - 1, max(0, bisect_right(nodes, x) - 1))
            q = (
                base[i]
                + sum(t for a, b, t in terms if a < x < b)
                + sum(t for a, t in tail if a < x)
            )
            self.panels.append((l, y, s, q))
            y, s = y + s * (r - l) + q * (r - l) ** 2 / 2, s + q * (r - l)
        # 255 stores exactly the W whose full enclosure at 2.30 was proved in 276.
        self.wide = tuple(axial.initial())
        self.upper = [(F(c) / v, -F(u) / v) for u, v, c in self.wide if v > 0]
        self.crossings = sorted(
            {
                (a - c) / (m - b)
                for (a, b), (c, m) in combinations(self.upper, 2)
                if b != m
            }
        )
        release.curve.wall.guard.configure()
        assert self.cuts == release.curve.cuts()

    def at(self, panel, x):
        l, y, s, q = self.panels[panel]
        d = x - l
        return y + s * d + q * d * d / 2, s + q * d, q

    def check_curve(self):
        facets = [(-1, 0, -LEFT), (1, 0, RIGHT), *self.wide]
        grid = sorted(
            set(self.cuts) | {F(i, 8) for i in range(-40, 56) if LEFT < F(i, 8) < RIGHT}
        )
        distance = None
        for i, (l, r) in enumerate(pairwise(self.cuts)):
            q = self.panels[i][3]
            assert q <= 0
            for t in (l, (3 * l + r) / 4, (l + r) / 2, (l + 3 * r) / 4, r):
                y, s, _ = self.at(i, t)
                raw = release.curve.graph(t)
                assert raw[:2] == (y, s) and (not l < t < r or raw[2] == q)
                assert y > 0
            if i + 1 < len(self.panels):
                assert self.at(i, r)[:2] == self.at(i + 1, r)[:2]
            # The tangent intercept has derivative -x*q on this closed panel.
            ends = [l, r] + ([F(0)] if l < 0 < r else [])
            intercept = min(self.at(i, x)[0] - x * self.at(i, x)[1] for x in ends)
            slope2 = max(self.at(i, t)[1] ** 2 for t in (l, r))
            d2 = intercept**2 / (1 + slope2)
            assert intercept > 0 and d2 > RADIUS**2
            distance = min(distance, d2) if distance is not None else d2
        for t in grid:
            i = min(len(self.panels) - 1, bisect_right(self.cuts, t) - 1)
            y, s, _ = self.at(i, t)
            facets.append((-s, 1, y - t * s))
        assert list(release.curve.facets()) == facets
        # Reflection across y=0 gives the lower side of every graph support.
        for u, v, c in facets:
            for n in (v, -v):
                assert c > 0 and c * c > RADIUS**2 * (u * u + n * n)
        return distance, facets

    def check_box(self, i, j, n, l, r, top):
        a, b = self.cuts[i : i + 2]
        assert 0 <= j < n and (l, r) == (a + (b - a) * j / n, a + (b - a) * (j + 1) / n)
        floor = min(self.at(i, t)[0] for t in (l, r))
        coarse = min(max(c + m * t for t in (l, r)) for c, m in self.upper) - floor
        assert F((1024 * coarse).__ceil__(), 1024) == top and top >= 0
        # On each affine part of the actual polygonal roof, W-Y is convex.
        # Its maximum occurs at an endpoint or at a roof switch.
        points = [l, r, *(x for x in self.crossings if l < x < r)]
        actual = max(
            min(c + m * x for c, m in self.upper) - self.at(i, x)[0] for x in points
        )
        assert actual <= top
        return top - actual


def expected_rows(i, method):
    def scaled(name):
        return [tuple(F(v, 8) for v in row) for row in source(name)[str(i)]]

    if method == "fitted":
        return scaled("291-fitted-rows.json")
    if method == "supplement":
        return scaled("292-fitted-rows.json")
    assert method == "previous"
    if i >= 17:
        return scaled("285-fitted-rows.json")
    rows = [
        *source("265-shifted-rows.json")[str(i)],
        *source("258-rear-rows.json"),
        *source("254-rear-rows.json"),
        *source("268-extra-rows.json").get(str(i), ()),
    ]
    assert str(i) not in source("274-trained-rows.json")
    return list(dict.fromkeys(tuple(F(v) for v in row) for row in rows))


def check_routing(geom, i, j, n, method):
    rows = expected_rows(i, method)
    assert rows and all(
        len(row) == 3 and row[0] >= 32 and 0 <= row[1] < 256 for row in rows
    )
    wall = release.curve.wall

    def delivered(index, part, parts, widen):
        assert (index, part, parts) == (i, j, n)
        assert wall.rear.A == RADIUS and wall.rear.OFFSET == 0 and widen == F(69, 64)
        assert [tuple(F(v) for v in r) for r in wall.rear.ROWS] == rows
        assert tuple(wall.guard.graph_region()[i : i + 2]) == tuple(
            geom.cuts[i : i + 2]
        )
        a, b = geom.cuts[i : i + 2]
        l, r = (a + (b - a) * t / n for t in (j, j + 1))
        for x in (l, (l + r) / 2, r):
            actual = wall.rear.pair.spline.graph(x)
            assert actual[:2] == geom.at(i, x)[:2] and (
                x in (l, r) or actual[2] == geom.at(i, x)[2]
            )
        curvature = geom.panels[i][3]
        slope2 = max(geom.at(i, x)[1] ** 2 for x in (l, r))
        minimum = -curvature / (1 + slope2 - curvature)
        lower = F((512 * minimum).__floor__(), 512)
        assert F(wall.rear.pair.cell_lower((l, r, 0, 0))) == lower
        return True

    with patch.object(wall.rear, "run", delivered):
        assert release.verify((i, j, n), method) is True


def audit(path, jobs=0, transcript=None, spectrum=False):
    report = sys.stderr if jobs else sys.stdout
    geom = Geometry()
    distance, facets = geom.check_curve()
    if spectrum:
        counter = release.curve.wall.guard.roof.poly.spectrum
        counts, cells = counter.count(facets, F(1, 32), F(4097, 4096))
        assert counts == [2, 0] and cells == 30142
        print("Independent facet count through 4097/4096:", counts, cells, file=report)
    if path is None:
        print(
            "106 panels; smallest certified squared upper tangent distance",
            float(distance),
            file=report,
        )
        return
    with path.open() as stream:
        records = list(csv.DictReader(stream, delimiter="\t"))
    pieces = {i: [] for i in range(len(geom.panels))}
    counts = Counter()
    methods = set()
    expected = {}
    for row in records:
        i, j, n = (int(row[k]) for k in ("panel", "part", "parts"))
        x, z, h = (F(row[k]) for k in ("x_lower", "x_upper", "max_offset"))
        geom.check_box(i, j, n, x, z, h)
        pieces[i].append((F(j, n), F(j + 1, n)))
        method = row["method"]
        methods.add((i, method))
        key = (i, j, n, method)
        assert key not in expected
        expected[key] = (
            i,
            j,
            n,
            x,
            z,
            h,
            *(int(row[k]) for k in ("spatial", "curvature", "projective")),
        )
        for k in ("spatial", "curvature", "projective"):
            value = int(row[k])
            assert value > 0
            counts[k] += value
        assert int(row["projective"]) >= int(row["curvature"])
    for intervals in pieces.values():
        ordered = sorted(intervals)
        assert ordered and ordered[0][0] == 0 and ordered[-1][1] == 1
        assert all(a[1] == b[0] for a, b in pairwise(ordered))
    for key in expected:
        check_routing(geom, *key)
    print(
        len(records),
        "rectangles;",
        len(methods),
        "panel/method assignments;",
        dict(counts),
        file=report,
        flush=True,
    )
    if transcript:
        seen = set()
        for line in transcript.read_text().splitlines():
            fields = line.split("\t")
            assert len(fields) == 10
            result = (
                *map(int, fields[:3]),
                *map(F, fields[3:6]),
                *map(int, fields[6:9]),
            )
            key = (*result[:3], fields[9])
            assert key not in seen and expected[key] == result
            seen.add(key)
        assert seen == set(expected)
        print(
            "Independent numerical transcript matches every rectangle, offset, method and count.",
            file=report,
        )
    if jobs:
        with ProcessPoolExecutor(jobs) as pool:
            work = {
                pool.submit(release.verify, key[:3], key[3]): key for key in expected
            }
            for finished in as_completed(work):
                key = work[finished]
                result = finished.result()
                assert result == expected[key], (key, result, expected[key])
                print(*result, key[3], sep="\t", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--geometry-only", action="store_true")
    p.add_argument("--manifest", type=Path, default=directory / "291-fitted-replay.tsv")
    p.add_argument(
        "--replay-jobs",
        type=int,
        default=0,
        help="Run the outward checker independently on every audited rectangle.",
    )
    p.add_argument(
        "--transcript",
        type=Path,
        help="Compare ten tab-separated fields per independently replayed piece.",
    )
    p.add_argument(
        "--spectrum",
        action="store_true",
        help="Check parity counts on the reconstructed facets.",
    )
    args = p.parse_args()
    audit(
        None if args.geometry_only else args.manifest,
        args.replay_jobs,
        args.transcript,
        args.spectrum,
    )
