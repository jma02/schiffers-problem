"""Check the fixed two-mode polygon at a larger native radius."""

import argparse
import csv
import json
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
wall = import_module("304-fixed-wall")
axial = import_module("305-axial-caps")
envelope = import_module("306-envelope")
TARGET = F(11503, 5000)
MANIFEST = Path(__file__).with_suffix(".jsonl")


def inherited_pieces(rows):
    shoulder = import_module("308-shoulder")
    assert TARGET <= shoulder.RADIUS
    pieces = {}
    with Path(__file__).with_name("308-shoulder.tsv").open() as source:
        for record in csv.DictReader(source, delimiter="\t"):
            piece = tuple(int(record[name]) for name in ("panel", "part", "parts"))
            assert piece not in pieces and F(record["min_offset"]) == 0
            bounds = tuple(F(record[name]) for name in ("left", "right", "max_offset"))
            assert rows[piece][1][:3] == bounds
            pieces[piece] = tuple(int(record[name]) for name in ("spatial", "curvature", "projective"))
    assert len(pieces) == 12 and {p[0] for p in pieces} == {46, 47, 48}
    return pieces


def manifest():
    polar, cartesian, axes, transverse = {}, {}, {}, {}
    saved_walls = wall.manifest()
    inherited = inherited_pieces(saved_walls)
    axial_tasks = axial.regions()
    axial.check_geometry(axial_tasks)
    axial_boxes = {task[:3]: task[3] for task in axial_tasks}
    with MANIFEST.open() as stream:
        for line in stream:
            row = json.loads(line)
            stage = row["stage"]
            if stage == "polar":
                key = tuple(row["key"])
                cells = [tuple(map(F, box)) for box in row["rectangles"]]
                assert key not in polar and all(l <= r and b <= t for l, r, b, t in cells)
                counts = row["tested"], row["depth"], row["residual"]
                assert min(counts) >= 0
                polar[key] = (key, *counts, cells)
            elif stage == "cartesian":
                task = row["face"], tuple(map(F, row["rectangle"]))
                counts = tuple(row["counts"])
                assert task not in cartesian and len(counts) == 3 and min(counts) > 0
                cartesian[task] = counts
            elif stage == "axial":
                key = tuple(row["key"])
                counts = tuple(row["counts"])
                assert key not in axes and tuple(map(F, row["rectangle"])) == axial_boxes[key]
                assert len(counts) == 5 and min(counts[0], counts[2], counts[3]) > 0
                assert counts[1] >= 0 and 0 <= counts[4] <= 12
                axes[key] = counts
            else:
                assert stage == "wall"
                key = tuple(row["key"])
                counts = tuple(row["counts"])
                assert key not in transverse and len(counts) == 3 and min(counts) > 0
                method, values = saved_walls[key]
                assert tuple(map(F, row["bounds"])) == values[:3]
                if key in inherited:
                    assert F(row["radius"]) == F(461, 200) and row["method"] == "directional"
                    assert counts == inherited[key]
                else:
                    assert F(row["radius"]) == TARGET and row["method"] == method
                transverse[key] = counts
    envelope.A = TARGET
    envelope.configure()
    assert set(polar) == {p for p in envelope.physical.pieces() if p[0] == "wide"}
    assert len(polar) == 164 and len(axes) == 57 and len(transverse) == 205
    assert all(
        h > 0 and h * h > TARGET**2 * (u * u + v * v)
        for u, v, h in envelope.physical.wider_rows()
    )
    with patch.object(wall.wall.curve, "RADIUS", TARGET):
        wall.wall.curve.facets()
    assert set(axes) == set(axial_boxes) and set(transverse) == set(saved_walls)
    expected = set()
    for face in range(18):
        cells = [c for p, _, _, _, boxes in polar.values() if p[1] == face for c in boxes]
        merged = envelope.merge(cells)
        envelope.check_cover(cells, merged)
        expected.update((face, cell) for cell in merged)
    assert set(cartesian) == expected
    return polar, cartesian, axes, transverse


def checked_wall(task):
    piece, method = task
    result = wall.verify(piece, method, TARGET)
    assert result[:3] == piece and min(result[-3:]) > 0
    return result[-3:]


def checked_axial(task):
    result = axial.verify(TARGET, task)
    assert result[0] == TARGET and result[1:4] == task[:3]
    assert result[4:8] == task[3] and min(result[8], result[10], result[11]) > 0
    return result[8:]


def checked_screen(piece):
    envelope.A = TARGET
    result = envelope.screen(piece)
    assert result[0] == piece
    return result


def checked_cartesian(task):
    envelope.A = TARGET
    result = envelope.project(task)
    assert len(result) == 3 and min(result) > 0
    return result


def sum_checks(pool, check, tasks, expected):
    futures = {pool.submit(check, task): key for key, task in tasks.items()}
    totals = None
    for future in as_completed(futures):
        counts = future.result()
        assert counts == expected[futures[future]]
        if totals is None:
            totals = [0] * len(counts)
        for index, value in enumerate(counts):
            totals[index] += value
    return len(futures), totals


def run(stage, jobs):
    assert TARGET < F(461, 200)
    polar, cartesian, axes, transverse = manifest()
    if stage == "audit":
        print("Verified manifest coverage", len(polar), len(cartesian), len(axes), len(transverse))
        return
    with ProcessPoolExecutor(jobs) as pool:
        if stage == "wall":
            rows = wall.manifest()
            assert not wall.energy.failing_rows(TARGET, wall.energy.energy_rows())
            with patch.object(wall.wall.curve, "RADIUS", TARGET):
                wall.wall.curve.facets()
            inherited = inherited_pieces(rows)
            tasks = [(p, m) for p, (m, _) in rows.items() if p not in inherited]
            tasks.sort(key=lambda item: -rows[item[0]][1][-1])
            assert len(tasks) == 193
            print("Wall pieces and totals", sum_checks(pool, checked_wall, {t[0]: t for t in tasks}, transverse))
        elif stage == "axial":
            tasks = axial.regions()
            axial.check_geometry(tasks)
            assert len(tasks) == 57
            print("Axial rectangles and totals", sum_checks(pool, checked_axial, {t[:3]: t for t in tasks}, axes))
        else:
            envelope.A = TARGET
            envelope.configure()
            pieces = [p for p in envelope.physical.pieces() if p[0] == "wide"]
            assert len(set(pieces)) == len(pieces) == 164
            faces = defaultdict(list)
            unresolved = 0
            for future in as_completed([pool.submit(checked_screen, p) for p in pieces]):
                result = future.result()
                p, _, _, n, cells = result
                assert result == polar[p]
                unresolved += n
                faces[p[1]].extend(cells)
            assert set(faces) == set(range(18))
            tasks = []
            for face, cells in faces.items():
                merged = envelope.merge(cells)
                envelope.check_cover(cells, merged)
                tasks.extend((face, box) for box in merged)
            print("Polar pieces and residual cells", len(pieces), unresolved, flush=True)
            print("Cartesian rectangles and totals", sum_checks(pool, checked_cartesian, {t: t for t in tasks}, cartesian))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("audit", "envelope", "axial", "wall"))
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    run(args.stage, args.jobs)
