"""Check selected contact panels of the uniformly lifted rear and forward curves."""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache, partial
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
front = import_module("279-forward-roof")
rear = import_module("280-rear-roof")
RADIUS = F(457, 200)
LIFT = F(1, 64)
rear_base, front_base = rear.curve.graph, front.curve.graph


@cache
def lifted_graph(graph, height, x):
    y, slope, second = graph(x)
    return y + height, slope, second


def verify(job, radius=None, height=None):
    radius = RADIUS if radius is None else radius
    height = LIFT if height is None else height
    if job[0] < 52:
        profile = partial(lifted_graph, rear_base, height)
        with patch.object(rear, "RADIUS", radius), patch.object(rear.curve, "graph", profile):
            return rear.verify(job)
    profile = partial(lifted_graph, front_base, height)
    with patch.object(front.curve, "RADIUS", radius), patch.object(front.curve, "graph", profile):
        return front.verify(job)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", type=int, nargs="+", required=True)
    parser.add_argument("--radius", type=F, default=RADIUS)
    parser.add_argument("--lift", type=F, default=LIFT)
    parser.add_argument("--parts", type=int, default=1)
    parser.add_argument("--jobs", type=int, default=1)
    opts = parser.parse_args()
    assert opts.lift >= 0 and opts.radius > 0
    assert opts.parts > 0 and all(0 <= i <= 104 for i in opts.panels)
    rear.curve.geometry()
    front.curve.geometry()
    tasks = [(i, j, opts.parts) for i in opts.panels for j in range(opts.parts)]
    errors = 0
    with ProcessPoolExecutor(opts.jobs) as pool:
        futures = {pool.submit(verify, t, opts.radius, opts.lift): t for t in tasks}
        for f in as_completed(futures):
            try:
                print(*f.result(), sep="\t", flush=True)
            except RuntimeError as exc:
                print("Unresolved", *futures[f], exc, sep="\t", flush=True)
                errors += 1
    if errors:
        sys.exit(f"{errors} unresolved pieces")
