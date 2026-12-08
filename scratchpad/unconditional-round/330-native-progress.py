"""Resume the Cartesian and fitted-wall certificates at native radius 2.301."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from csv import DictReader
from fcntl import LOCK_EX, LOCK_NB, flock
from fractions import Fraction as F
from importlib import import_module
from io import StringIO
from itertools import zip_longest
import json
from multiprocessing import get_context
from pathlib import Path
import sys
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
old = import_module("323-native-replay")
base = old.base
radius = F(2301, 1000)
record = Path(__file__).with_suffix(".jsonl")


def key(row):
    if row["stage"] == "cartesian":
        return ("cartesian", row["face"], tuple(map(F, row["rectangle"])))
    assert row["stage"] == "wall"
    return ("wall", tuple(row["key"]))


def prerequisites(bank):
    coarse = import_module("307-coarse-supports")
    coarse.check_stages()
    assert radius <= old.TARGET == coarse.RADIUS <= coarse.FAR_RADIUS
    with (directory / "307-coarse-supports.tsv").open() as stream:
        rows = [r for r in DictReader(stream, delimiter="\t") if F(r["native_radius"]) == old.TARGET]
    assert len(rows) == len({r["guard"] for r in rows}) == len(coarse.STAGES)
    assert {r["guard"] for r in rows} == set(coarse.FACETS)
    assert all(int(r["polar_boxes"]) > 0 and int(r["depth"]) >= 0 for r in rows)
    coarse.far_guard(coarse.FAR_RADIUS)
    base.TARGET = radius
    inherited = base.inherited_pieces(bank)
    exempt = {p[0] for p in inherited}
    assert exempt == {46, 47, 48}
    assert {p for p in bank if p[0] in exempt} == set(inherited)
    energy_rows = [r for r in base.wall.energy.energy_rows() if r[0] not in exempt]
    assert not base.wall.energy.failing_rows(radius, energy_rows)
    with patch.object(base.wall.wall.curve, "RADIUS", radius):
        base.wall.wall.curve.facets()
    assert all(h > 0 and h*h > old.TARGET**2 * (u*u+v*v)
               for u, v, h in base.envelope.physical.wider_rows())


def inventory():
    # The 323 audit reports its historical axial count, preceding both closed parents.
    with redirect_stdout(StringIO()):
        rows = old.audit()
    bank = base.wall.manifest()
    prerequisites(bank)
    polar = defaultdict(list)
    for row in rows:
        if row["stage"] == "polar":
            assert F(row["radius"]) == old.TARGET
            polar[row["key"][1]].extend(tuple(map(F, box)) for box in row["rectangles"])
    assert set(polar) == set(range(18))
    # old.audit() checked the exact covering sections for these same merged boxes.
    total = {}
    for face, cells in polar.items():
        for box in base.envelope.merge(cells):
            row = dict(stage="cartesian", face=face, rectangle=list(map(str, box)))
            total[key(row)] = row
    for piece, (method, bounds) in bank.items():
        row = dict(stage="wall", key=list(piece), method=method, bounds=list(map(str, bounds[:3])))
        total[key(row)] = row
    prior = {key(r) for r in rows if r["stage"] in ("cartesian", "wall")}
    assert Counter(k[0] for k in total) == {"cartesian": 441, "wall": 205}
    assert prior <= total.keys() and Counter(k[0] for k in prior) == {"cartesian": 166, "wall": 19}
    return {k: r for k, r in total.items() if k not in prior}, bank


def validate(inventory):
    seen = {}
    if record.exists():
        with record.open() as stream:
            for line in stream:
                row = json.loads(line)
                k = key(row)
                assert k in inventory and k not in seen and F(row["radius"]) == radius
                assert all(row[name] == value for name, value in inventory[k].items())
                assert ("counts" in row) != ("error" in row)
                if "counts" in row:
                    assert len(row["counts"]) == 3 and all(type(v) is int and v > 0 for v in row["counts"])
                else:
                    assert isinstance(row["error"], str) and row["error"]
                seen[k] = row
    return seen


def check(row):
    base.TARGET = radius
    out = dict(row, radius=str(radius))
    try:
        if row["stage"] == "cartesian":
            result = base.checked_cartesian((row["face"], tuple(map(F, row["rectangle"]))))
        else:
            result = base.checked_wall((tuple(row["key"]), row["method"]))
    except (AssertionError, RuntimeError) as exc:
        out["error"] = repr(exc)
    else:
        out["counts"] = list(result)
    return out


def report(seen):
    for stage, prior, count in (("cartesian", 166, 441), ("wall", 19, 205)):
        outcomes = [r for k, r in seen.items() if k[0] == stage]
        accepted = sum("counts" in r for r in outcomes)
        print(f"{stage} {prior+accepted}/{count} certified, {len(outcomes)-accepted} unresolved,"
              f" {count-prior-len(outcomes)} unattempted", flush=True)


def ordered(rows, bank):
    with (directory / "315-native-radius.jsonl").open() as stream:
        old_cost = {key(r): r["counts"][-1] for line in stream if
                    (r := json.loads(line))["stage"] == "cartesian"}
    cart = sorted((r for r in rows if r["stage"] == "cartesian"),
                  key=lambda r: (old_cost.get(key(r), 10**12), key(r)))
    wall = sorted((r for r in rows if r["stage"] == "wall"),
                  key=lambda r: (bank[tuple(r["key"])][1][-1], key(r)))
    return [r for pair in zip_longest(cart, wall) for r in pair if r is not None]


def run(opts):
    with record.open("a+") as stream:
        try:
            flock(stream, LOCK_EX | LOCK_NB)
        except BlockingIOError:
            raise SystemExit("An incremental radius-2.301 sweep is already running.")
        available, bank = inventory()
        seen = validate(available)
        report(seen)
        tasks = ordered([r for k, r in available.items() if k not in seen
                         and opts.stage in ("both", k[0])], bank)
        if opts.limit is not None:
            tasks = tasks[:opts.limit]
        print(f"Starting {len(tasks)} native checks in fresh workers.", flush=True)
        with get_context("spawn").Pool(opts.jobs, maxtasksperchild=1) as pool:
            for result in pool.imap_unordered(check, tasks, chunksize=1):
                stream.write(json.dumps(result, separators=(",", ":")) + "\n")
                stream.flush()
                seen[key(result)] = result
                if "error" in result or len(seen) % 10 == 0:
                    report(seen)
        report(seen)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("audit", "run", "replay"))
    parser.add_argument("--stage", choices=("both", "cartesian", "wall"), default="both")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limit", type=int)
    options = parser.parse_args()
    assert options.jobs > 0 and (options.limit is None or options.limit > 0)
    if options.command == "run":
        run(options)
    else:
        available, _ = inventory()
        seen = validate(available)
        report(seen)
        if options.command == "replay":
            tasks = [available[k] for k, r in seen.items() if "counts" in r
                     and options.stage in ("both", k[0])]
            with get_context("spawn").Pool(options.jobs, maxtasksperchild=1) as pool:
                for result in pool.imap_unordered(check, tasks, chunksize=1):
                    assert result == seen[key(result)]
            print(f"Replayed {len(tasks)} accepted native checks.", flush=True)
