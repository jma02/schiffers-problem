"""Check the 18 faces of W at a=4601/2000, conditional on the coarse supports of 186."""

import argparse
import csv
import json
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import partial
from importlib import import_module
from itertools import pairwise
from math import ceil, floor, isqrt
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
envelope = import_module("276-envelope")
physical = envelope.physical
front = envelope.front
pair = envelope.pair
ordinary_prepare = front.prepare
A = F(4601, 2000)


def configure():
    physical.RADIUS = A
    physical.WIDEN = envelope.SCALE
    physical.configure()


def screen(piece):
    configure()
    polygon = physical.roof.poly
    outer = polygon.outer
    guards = polygon.grid.reflected(
        [
            outer.FINAL_RIGHT,
            outer.LEFT,
            outer.HORIZONTAL,
            outer.FINAL_REAR,
            outer.FRONT,
            *outer.MIDDLE,
        ]
    )
    assert set(guards) <= set(polygon.OUTER)
    assert set(polygon.OUTER) - set(guards) == {(-1, 0, F(21, 4))}
    assert physical.wider_rows() == [
        (u, v, envelope.SCALE * physical.roof.DILATION * c)
        for u, v, c in polygon.FACETS
    ]
    assert all(
        c > 0 and c * c > A * A * (u * u + v * v) for u, v, c in physical.wider_rows()
    )
    with patch.object(polygon, "OUTER", guards), patch.object(envelope.old, "A", A):
        key, boxes, level, residual, cells = envelope.old.collect(piece)
    return key, boxes, level, residual, cells


def merge(cells):
    blocks = {}
    for left, right, bottom, top in cells:
        # The right/top edge belongs to the preceding closed mesh box. Singleton
        # intervals on a mesh line are assigned to the box starting there.
        for i in range(floor(left * 8), max(floor(left * 8) + 1, ceil(right * 8))):
            for j in range(
                floor(bottom * 8), max(floor(bottom * 8) + 1, ceil(top * 8))
            ):
                cell = (
                    max(left, F(i, 8)),
                    min(right, F(i + 1, 8)),
                    max(bottom, F(j, 8)),
                    min(top, F(j + 1, 8)),
                )
                assert cell[0] <= cell[1] and cell[2] <= cell[3]
                if (i, j) in blocks:
                    l, r, b, t = blocks[i, j]
                    cell = (
                        min(l, cell[0]),
                        max(r, cell[1]),
                        min(b, cell[2]),
                        max(t, cell[3]),
                    )
                blocks[i, j] = cell
    return sorted(blocks.values())


def distance_squared(lo, hi):
    return F(0) if lo <= 0 <= hi else min(lo * lo, hi * hi)


def check_cover(source, merged):
    """Sweep the rational x edges of each original rectangle and check its vertical section."""
    for l, r, b, t in source:
        nearby = [
            c for c in merged if c[0] <= r and c[1] >= l and c[2] <= t and c[3] >= b
        ]
        edges = sorted({l, r, *(x for c in nearby for x in c[:2] if l < x < r)})
        strips = [(l, r)] if l == r else pairwise(edges)
        for xl, xr in strips:
            intervals = sorted(
                (lo, hi) for cl, cr, lo, hi in nearby if cl <= xl <= xr <= cr
            )
            assert any(lo <= b <= hi for lo, hi in intervals)
            reached = b
            for lo, hi in intervals:
                if lo <= reached:
                    reached = max(reached, hi)
            assert reached >= t


def prepare(face, cell):
    finite = ordinary_prepare(cell)
    l, r, b, t = cell
    nx, ny, _ = physical.wider_rows()[face]
    if ny:
        assert ny == 1
        bottom, top = b - max(nx * l, nx * r), t - min(nx * l, nx * r)
        length = pair.const(1 + nx * nx).sqrt()
    else:
        assert nx in (-1, 1)
        bottom, top = b, t
        length = pair.const(1)
    radius_squared = distance_squared(l, r) + distance_squared(bottom, top)
    anchor = F(isqrt(floor(64**2 * radius_squared)), 64)
    assert 2 < A < anchor < 24 and anchor**2 <= radius_squared
    assert pair.A == A and pair.w.wall.ORDER == 24
    tails = pair.w.jets.tail_table(A, anchor).copy()
    first = length * tails[2, 2].sqrt()
    tails["primitive_weights"] = (
        tails[2, 0].sqrt(),
        first,
        length.sqr() * tails[2, 4].sqrt(),
        first,
    )
    return (*finite[:4], tails)


def project(task):
    i, cell = task
    configure()
    with (
        patch.multiple(envelope.old, A=A, bank=lambda i: envelope.bank(A, i)),
        patch.object(front, "prepare", partial(prepare, i)),
    ):
        if i in (0, 14):
            with patch.object(
                front, "verify", lambda c: envelope.axial_cell(c, i == 0)
            ):
                return envelope.project(A, i, [cell])
        return envelope.project(A, i, [cell])


def manifest():
    configure()
    pieces = {t for t in physical.pieces() if t[0] == "wide"}
    assert len(pieces) == 164
    polar = {}
    faces = defaultdict(list)
    with (directory / "306-polar.jsonl").open() as f:
        for line in f:
            key, boxes, level, residual, raw = json.loads(line)
            piece = tuple(key)
            cells = [tuple(map(F, c)) for c in raw]
            assert (
                piece in pieces
                and piece not in polar
                and boxes >= 0
                and level >= 0
                and residual >= 0
            )
            assert all(l <= r and b <= t for l, r, b, t in cells)
            polar[piece] = (piece, boxes, level, residual, cells)
            faces[piece[1]].extend(cells)
    assert set(polar) == pieces and set(faces) == set(range(18))
    needed = set()
    for i, cs in faces.items():
        merged = merge(cs)
        check_cover(cs, merged)
        needed.update((i, c) for c in merged)
    accepted = {}
    with (directory / "306-cartesian.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (
                int(row["face"]),
                tuple(F(row[n]) for n in ("left", "right", "bottom", "top")),
            )
            counts = tuple(int(row[n]) for n in ("spatial", "curvature", "projective"))
            assert key in needed and key not in accepted and min(counts) > 0
            accepted[key] = counts
    assert needed == set(accepted)
    return polar, accepted


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--face", type=int, nargs="+")
    opts = parser.parse_args()
    polar, cart = manifest()
    if opts.audit:
        counts = [sum(cs[k] for cs in cart.values()) for k in range(3)]
        print(
            f"{len(polar)} complete polar pieces, {sum(row[3] for row in polar.values())} residual polar cells, {len(cart)} Cartesian rectangles and final counts {counts}."
        )
    else:
        select = set(range(18)) if opts.face is None else set(opts.face)
        assert select and select <= set(range(18))
        with ProcessPoolExecutor(opts.jobs) as pool:
            jobs = {pool.submit(screen, k): k for k in polar if k[1] in select}
            for f in as_completed(jobs):
                k = jobs[f]
                assert f.result() == polar[k], k
                print("polar", *k[1:], sep="\t", flush=True)
            jobs = {pool.submit(project, k): k for k in cart if k[0] in select}
            for f in as_completed(jobs):
                k = jobs[f]
                counts = f.result()
                assert counts == cart[k], (k, counts, cart[k])
                print("cartesian", k[0], *k[1], *counts, sep="\t", flush=True)
