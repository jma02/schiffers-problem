"""Verify zero-offset rear contacts using a common, unrestricted monopole."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
rear = import_module("254-rear-projective")
A = F(227, 100)
ROWS = json.loads(Path(__file__).with_name("258-rear-rows.json").read_text())


def dual(guide, rho):
    gram, linear = guide
    t = rear.front.transfer(rho)
    normal = t @ gram @ t.T
    i = np.arange(6)
    normal[:, i, i] *= 1 + (0.04 if rho < 0.34 else 0.2)
    return np.linalg.solve(normal, t @ linear)


def run(panel, part=0, parts=1, widen=F(1), a=A):
    """Cover one panel or an equal subdivision in the dilated original polygon."""
    a = F(a)
    with patch.multiple(rear, A=a, OFFSET=F(0), ROWS=ROWS, dual=dual):
        rear.energy_rows.cache_clear()
        try:
            return rear.run(panel, part, parts, widen)
        finally:
            rear.energy_rows.cache_clear()


def check_moment():
    moment = import_module("251-rear-moment")
    data = json.loads(Path(__file__).with_name("258-moment.json").read_text())
    assert F(*data["extra"]) == -F(1, 16)
    with patch.object(moment.guard, "SHIFT", F(1, 16)):
        moment.guard.configure()
        for radius in (F(56, 25), F(9, 4), A):
            moment.run(dict(data, a=[radius.numerator, radius.denominator]))


def task(args):
    panel, widen, radius = args
    return (*run(panel, widen=widen, a=radius), widen)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    group = p.add_mutually_exclusive_group()
    group.add_argument("--panel", type=int, default=20)
    group.add_argument("--all", action="store_true")
    group.add_argument("--moment", action="store_true")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--part", type=int, default=0)
    p.add_argument("--parts", type=int, default=1)
    p.add_argument("--widen", type=F, default=F(1))
    p.add_argument("--radius", type=F, default=A)
    args = p.parse_args()
    if args.moment:
        check_moment()
    elif args.all:
        with ProcessPoolExecutor(args.jobs) as pool:
            for row in pool.map(
                task, [(i, args.widen, args.radius) for i in range(17, 31)]
            ):
                print(*row, sep="\t", flush=True)
    else:
        print(
            *run(args.panel, args.part, args.parts, args.widen, args.radius),
            args.widen,
            sep="\t",
            flush=True,
        )
