"""Exclude the three near-axis forward support strips at native kR=2.23."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from fractions import Fraction as F
from importlib import import_module
from io import StringIO
from pathlib import Path
import re
import sys
from unittest.mock import patch


sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("237-native-radius")
jet = previous.roof.jet
RADIUS = F(223, 100)
CAP = F(46735, 8192)
ROWS = (
    (210, 156, 116), (212, 156, 116), (215, 158, 117), (218, 159, 117),
    (226, 161, 117), (233, 163, 118), (243, 160, 114), (218, 152, 111),
    (200, 150, 115), (250, 164, 116),
)


def verify(piece):
    previous.RADIUS = RADIUS
    previous.configure(RADIUS, True, "237-weights.json")
    assert previous.roof.expanded_rows()[14] == (1, 0, CAP)
    assert previous.roof.lib.fit.SPLIT_COUNTS[14, 0] == 8 and 0 <= piece <= 2
    empty = tuple(z[:0] for z in jet.bank(RADIUS, 1, 0))
    checked = previous.roof.lib.augment(RADIUS, empty, ROWS)

    def bank(a, nx, ny):
        assert a == RADIUS and (nx, ny) == (1, 0)
        return checked

    output = StringIO()
    with redirect_stdout(output), patch.object(jet, "bank", bank):
        previous.pre(14, 0, piece)
    levels = re.findall(r"level (\d+), (\d+) boxes, (\d+) unresolved", output.getvalue())
    assert levels and int(levels[-1][2]) == 0
    return piece, sum(int(row[1]) for row in levels), int(levels[-1][0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--piece", type=int, choices=range(3))
    args = parser.parse_args()
    tasks = range(3) if args.piece is None else (args.piece,)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for j, boxes, depth in pool.map(verify, tasks):
            print(f"row 14 0 {j}\t{boxes}\t{depth}", flush=True)
