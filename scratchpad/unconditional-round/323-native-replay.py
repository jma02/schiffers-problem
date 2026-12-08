"""Replay the 315 enclosure stages at native radius 461/200 and emit each result."""

import argparse
import json
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
base = import_module("315-native-radius")
TARGET = F(461, 200)
base.TARGET = TARGET


def encode(row):
    print(json.dumps(row, default=str, separators=(",", ":")), flush=True)


def run(stage, jobs, polar_path):
    if stage == "polar":
        env = base.envelope
        env.A = TARGET
        env.configure()
        tasks = [p for p in env.physical.pieces() if p[0] == "wide"]
        assert len(set(tasks)) == len(tasks) == 164
        worker = base.checked_screen
    elif stage == "wall":
        bank = base.wall.manifest()
        inherited = base.inherited_pieces(bank)
        for key, counts in inherited.items():
            encode(dict(stage="wall", key=key, bounds=bank[key][1][:3],
                        method="directional", radius=TARGET, counts=counts))
        exempt = {p[0] for p in inherited}
        rows = [v for v in base.wall.energy.energy_rows() if v[0] not in exempt]
        assert not base.wall.energy.failing_rows(TARGET, rows)
        with patch.object(base.wall.wall.curve, "RADIUS", TARGET):
            base.wall.wall.curve.facets()
        tasks = [(p, m) for p, (m, _) in bank.items() if p not in inherited]
        tasks.sort(key=lambda item: -bank[item[0]][1][-1])
        assert len(tasks) == 193
        worker = base.checked_wall
    elif stage == "axial":
        tasks = base.axial.regions()
        base.axial.check_geometry(tasks)
        assert len(tasks) == 57
        worker = base.checked_axial
    else:
        assert stage == "cartesian"
        faces = defaultdict(list)
        seen = set()
        for line in polar_path.read_text().splitlines():
            row = json.loads(line)
            assert row["stage"] == "polar" and "error" not in row and row["radius"] == str(TARGET)
            p = tuple(row["key"])
            assert p not in seen
            seen.add(p)
            faces[p[1]].extend(tuple(map(F, b)) for b in row["rectangles"])
        base.envelope.A = TARGET
        base.envelope.configure()
        assert seen == {p for p in base.envelope.physical.pieces() if p[0] == "wide"}
        tasks = []
        for face, boxes in faces.items():
            merged = base.envelope.merge(boxes)
            base.envelope.check_cover(boxes, merged)
            tasks.extend((face, b) for b in merged)
        assert len(set(tasks)) == len(tasks)
        worker = base.checked_cartesian
    errors = 0
    with ProcessPoolExecutor(jobs) as pool:
        futures = {pool.submit(worker, t): t for t in tasks}
        for future in as_completed(futures):
            task = futures[future]
            row = dict(stage=stage, radius=TARGET)
            if stage == "wall":
                p, m = task
                row.update(key=p, method=m, bounds=bank[p][1][:3])
            elif stage == "polar":
                row["key"] = task
            elif stage == "axial":
                row.update(key=task[:3], rectangle=task[3])
            else:
                row.update(face=task[0], rectangle=task[1])
            try:
                result = future.result()
                if stage == "polar":
                    p, tested, depth, residual, boxes = result
                    assert p == task
                    row.update(tested=tested, depth=depth, residual=residual, rectangles=boxes)
                else:
                    row["counts"] = result
            except (AssertionError, RuntimeError) as exc:
                row["error"] = repr(exc)
                errors += 1
            encode(row)
    if errors:
        raise SystemExit(f"{errors} unresolved {stage} pieces")


def audit():
    """Check every saved box and report exactly which stages have full coverage."""
    rows = [json.loads(line) for line in
            Path(__file__).with_name("323-native-progress.jsonl").read_text().splitlines()]
    bank = base.wall.manifest()
    inherited = base.inherited_pieces(bank)
    aregions = base.axial.regions()
    base.axial.check_geometry(aregions)
    axes = {t[:3]: t[3] for t in aregions}
    bystage = defaultdict(dict)
    faces = defaultdict(list)
    for r in rows:
        stage, radius = r["stage"], F(r["radius"])
        assert radius in (TARGET, F(2301, 1000))
        key = (r["face"], tuple(map(F, r["rectangle"]))) if stage == "cartesian" else tuple(r["key"])
        assert key not in bystage[stage]
        bystage[stage][key] = r
        if stage == "polar":
            assert radius == TARGET and min(r["tested"],r["depth"],r["residual"]) >= 0
            boxes = [tuple(map(F, b)) for b in r["rectangles"]]
            assert all(l <= u and b <= t for l, u, b, t in boxes)
            faces[key[1]].extend(boxes)
        elif stage == "wall":
            method, v = bank[key]
            assert tuple(map(F, r["bounds"])) == v[:3]
            assert len(r["counts"]) == 3 and min(r["counts"]) > 0
            if key in inherited:
                assert r["method"] == "directional" and radius == TARGET
                assert tuple(r["counts"]) == inherited[key]
            else:
                assert method == r["method"]
        elif stage == "axial":
            assert tuple(map(F, r["rectangle"])) == axes[key]
            counts = r["counts"]
            assert len(counts) == 5 and min(counts[0],counts[2],counts[3]) > 0
            assert counts[1] >= 0 and 0 <= counts[4] <= 12
        else:
            assert stage == "cartesian" and len(r["counts"]) == 3 and min(r["counts"]) > 0
    env = base.envelope
    env.A = TARGET
    env.configure()
    polar = {p for p in env.physical.pieces() if p[0] == "wide"}
    assert set(bystage["polar"]) == polar and len(polar) == 164
    cart = set()
    for i, boxes in faces.items():
        merged = env.merge(boxes)
        env.check_cover(boxes, merged)
        cart.update((i, b) for b in merged)
    for stage, expected in (("polar",polar),("cartesian",cart),("axial",set(axes)),("wall",set(bank))):
        assert set(bystage[stage]) <= expected
        print(f"{stage}: {len(bystage[stage])}/{len(expected)}")
    return rows


def replay_row(r):
    base.TARGET = F(r["radius"])
    stage = r["stage"]
    if stage == "polar":
        key = tuple(r["key"])
        p, tests, depth, residual, boxes = base.checked_screen(key)
        assert (p,tests,depth,residual) == (key,r["tested"],r["depth"],r["residual"])
        assert boxes == [tuple(map(F, b)) for b in r["rectangles"]]
        return
    if stage == "cartesian":
        counts = base.checked_cartesian((r["face"],tuple(map(F,r["rectangle"]))))
    elif stage == "axial":
        counts = base.checked_axial((*r["key"],tuple(map(F,r["rectangle"]))))
    elif r["method"] == "directional":
        shoulder = import_module("308-shoulder")
        counts = shoulder.verify(tuple(r["key"]))[-3:]
    else:
        counts = base.checked_wall((tuple(r["key"]),r["method"]))
    assert tuple(counts) == tuple(r["counts"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("polar", "cartesian", "axial", "wall", "audit", "recorded"))
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--polar", type=Path)
    args = parser.parse_args()
    if args.stage == "cartesian" and args.polar is None:
        parser.error("cartesian requires --polar with the completed polar output")
    if args.stage in ("audit", "recorded"):
        rows = audit()
        if args.stage == "recorded":
            # Legacy spatial caches assume one radius and geometry per process.
            groups = defaultdict(list)
            for row in rows:
                family = row["method"] if row["stage"] == "wall" else row["stage"]
                groups[(row["radius"], family)].append(row)
            for group in groups.values():
                with ProcessPoolExecutor(args.jobs) as pool:
                    list(pool.map(replay_row, group))
    else:
        run(args.stage, args.jobs, args.polar)
