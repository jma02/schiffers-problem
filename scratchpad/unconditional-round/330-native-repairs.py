"""Replay refinements of native-2.301 pieces with retained standard failures."""

from argparse import ArgumentParser
from importlib import import_module
from pathlib import Path
from unittest.mock import patch
import json
import sys

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
progress = import_module("330-native-progress")
manifest = Path(__file__).with_suffix(".jsonl")


def refined_wall(piece, method, depth):
    front = progress.base.wall.wall.curve.wall.rear.front
    original = front.projective.projective

    def subdivide(matrices, depth):
        return original(matrices, depth=max(extra_depth, depth))

    extra_depth = depth
    progress.base.TARGET = progress.radius
    with patch.object(front.projective, "projective", subdivide):
        return progress.base.checked_wall((piece, method))


def records(available, standard):
    result = {}
    if not manifest.exists():
        return result
    with manifest.open() as stream:
        for line in stream:
            row = json.loads(line)
            k = progress.key(row)
            assert k in standard and "error" in standard[k] and k not in result
            assert all(row[name] == v for name, v in available[k].items())
            assert row["stage"] == "wall" and row["radius"] == str(progress.radius)
            assert row["standard_error"] == standard[k]["error"]
            assert type(row["depth"]) is int and 10 < row["depth"] <= 24
            assert len(row["counts"]) == 3 and all(type(i) is int and i > 0 for i in row["counts"])
            result[k] = row
    return result


def complete(available, standard, repairs):
    effective = {**standard, **repairs}
    assert effective.keys() == available.keys() and all("counts" in r for r in effective.values())
    with (directory / "323-native-progress.jsonl").open() as stream:
        previous = [json.loads(line) for line in stream]
    axial = {tuple(row["key"]): tuple(map(progress.F, row["rectangle"]))
             for row in previous if row["stage"] == "axial"}
    assert len(axial) == 55
    forward = import_module("329-forward-parent")
    rear = import_module("330-rear")
    assert forward.forward.a == rear.radius == progress.radius
    assert forward.parent_key not in axial and rear.key not in axial and forward.parent_key != rear.key
    axial[forward.parent_key] = forward.parent
    axial[rear.key] = rear.parent
    assert len(forward.records) == len(rear.expected) == 16
    assert axial == {task[:3]: task[3] for task in progress.base.axial.regions()}
    print("Complete native-2.301 coverage: 164 polar strips, 441 Cartesian rectangles,"
          " 57 axial rectangles, 205 fitted-wall pieces.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("audit", "replay", "complete"))
    options = parser.parse_args()
    available, _ = progress.inventory()
    standard = progress.validate(available)
    repairs = records(available, standard)
    if options.command == "replay":
        # Each invocation of the native worker gets its own process and geometric caches.
        from multiprocessing import get_context
        with get_context("spawn").Pool(1, maxtasksperchild=1) as pool:
            for row in repairs.values():
                counts = pool.apply(refined_wall, (tuple(row["key"]), row["method"], row["depth"]))
                assert tuple(row["counts"]) == tuple(counts)
    progress.report({**standard, **repairs})
    print(f"{len(repairs)} full-piece repairs, with each original failed record retained.")
    if options.command == "complete":
        complete(available, standard, repairs)
