"""Check the unsigned raised graph over panels 60 through 100 at native radius 2.235."""

import argparse
import contextlib
import re
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
lift = import_module("245-translated-enclosure")
RADIUS = F(447, 200)
LEVEL = re.compile(r"Panel (\d+) level (\d+), (\d+) boxes, (\d+) unresolved")


class Levels:
    def __init__(self, limit):
        self.records = []
        self.limit = limit

    def write(self, line):
        m = LEVEL.fullmatch(line)
        if m:
            _, lev, n, remain = map(int, m.groups())
            self.records.append((lev, n, remain))
            if self.limit and (remain > self.limit or (lev >= 11 and remain)):
                raise ValueError(f"survey remaining {remain} at level {lev}")
        return len(line)

    def flush(self):
        pass


def jobs():
    jobs = [
        p
        for p in lift.pieces()
        if p[0] in ("graph", "fine", "fringe") and 60 <= p[1] <= 100
    ]
    assert len(set(jobs)) == 347
    assert Counter(p[0] for p in jobs) == {"graph": 157, "fine": 32, "fringe": 158}
    return jobs


def method(job):
    kind, i, _ = job
    return "Cartesian" if kind == "graph" and i <= 95 else "polar"


def check(job, limit=0):
    mode = method(job)
    if mode == "Cartesian":
        leaves, curves, depth = import_module("256-cartesian").run(job)
        return *job, mode, leaves, depth, curves, ""

    lift.RADIUS = RADIUS
    levels = Levels(limit)
    try:
        with contextlib.redirect_stdout(levels):
            lift.configure()
            lift.graph_piece(*job)
        assert levels.records and levels.records[-1][2] == 0
        assert [d for d, _, _ in levels.records] == list(range(len(levels.records)))
        return (
            *job,
            mode,
            sum(n for _, n, _ in levels.records),
            levels.records[-1][0],
            0,
            "",
        )
    except ValueError as err:
        return (
            *job,
            mode,
            sum(n for _, n, _ in levels.records),
            levels.records[-1][0],
            0,
            str(err),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--piece", nargs="+")
    parser.add_argument("--survey-limit", type=int, default=0)
    opts = parser.parse_args()
    todo = jobs()
    if opts.piece:
        prefix = opts.piece[0], *map(int, opts.piece[1:])
        todo = [p for p in todo if p[: len(prefix)] == prefix]
    assert todo and opts.workers > 0
    # Run the formerly expensive forward panels while other workers clear easier ones.
    old = {}
    for line in Path(__file__).with_name("245-replay.tsv").read_text().splitlines():
        fields = line.split()
        if fields and fields[0] in ("graph", "fine", "fringe"):
            old[(fields[0], int(fields[1]), int(fields[2]))] = int(fields[3])
    todo.sort(key=lambda p: old.get(p, 0), reverse=True)
    errors = []
    print(
        "kind\tpanel\tpart\tmethod\tspatial_count\tdepth\tcurvature_leaves\terror",
        flush=True,
    )
    with ProcessPoolExecutor(opts.workers) as pool:
        for future in as_completed(
            [pool.submit(check, t, opts.survey_limit) for t in todo]
        ):
            result = future.result()
            print(*result, sep="\t", flush=True)
            if result[-1]:
                errors.append(result)
    print(
        f"{len(todo) - len(errors)}/{len(todo)} forward raised-graph pieces closed.",
        flush=True,
    )
    if errors:
        sys.exit(1)
