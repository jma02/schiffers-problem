"""Count modes after raising one or both sides of a short part of the spectral enclosure."""

import argparse
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
physical = import_module("245-translated-enclosure")
spectral = physical.roof.poly.spectrum
MESH = F(1, 24)


def supporting_rows(cuts):
    rows = []
    for x in sorted(set(cuts) | {F(j, 8) for j in range(-38, 47)}):
        y, slope, _ = physical.previous.curve(x, physical.previous.TIP)
        row = -slope, F(1), y - x * slope
        if row not in rows:
            rows.append(row)
    return rows


def cap_slack(cuts, left, right, lift):
    rows = physical.wider_rows()
    for l, r in zip(cuts, cuts[1:]):
        l, r = max(l, left), min(r, right)
        if l >= r:
            continue
        x = (l + r) / 2
        y, slope, second = physical.previous.curve(x, physical.previous.TIP)
        for a, b, cap in rows:
            assert b in (0, 1)
            points = [l, r]
            if second and b:
                critical = x - (a + slope) / second
                if l < critical < r:
                    points.append(critical)
            for t in points:
                height = y + lift + slope * (t - x) + second * (t - x) ** 2 / 2
                assert a * t + b * height < cap


def raised_half(original, tangents, left, right, lift):
    i0, i1 = left / MESH, right / MESH
    assert i0.denominator == i1.denominator == 1
    local_rows = [(-1, 0, -left), (1, 0, right), *physical.wider_rows()]
    local_rows.extend((a, b, c + lift) for a, b, c in tangents)
    band = spectral.upper_moments(local_rows, MESH)
    assert all(i0 <= i < i1 for i, _ in band)
    upper = {cell: m for cell, m in original.items() if not i0 <= cell[0] < i1}
    upper.update(band)
    return upper


def count(upper, lower=None):
    if lower is None:
        matrix, seam = spectral.upper_system(dict(sorted(upper.items())), MESH, F(1))
        for i, weight in seam:
            matrix[i][i] += weight
        # The preliminary polygon already bounds the even sector by two.
        return spectral.fitted.inertia_bound(matrix, spectral.SAFETY), len(matrix)

    shift = 192
    full = {(i, shift + j): m for (i, j), m in upper.items()}
    for (i, j), (area, mx, my) in lower.items():
        full[i, shift - 1 - j] = area, mx, area - my
    assert min(j for _, j in full) > 0
    matrix, seam = spectral.upper_system(dict(sorted(full.items())), MESH, F(1))
    assert not seam
    return spectral.fitted.inertia_bound(matrix, spectral.SAFETY), len(matrix)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left", type=F)
    parser.add_argument("right", type=F)
    parser.add_argument("lift", type=F)
    parser.add_argument("--one-side", action="store_true")
    args = parser.parse_args()
    physical.configure()
    cuts = physical.graph_region()
    assert cuts[0] <= args.left < args.right <= cuts[-1] and args.lift > 0
    cap_slack(cuts, args.left, args.right, args.lift)
    tangents = supporting_rows(cuts)
    original = spectral.upper_moments(physical.ORIGINAL_ROWS() + tangents, MESH)
    upper = raised_half(original, tangents, args.left, args.right, args.lift)
    modes, cells = count(upper, original if args.one_side else None)
    sector = "all" if args.one_side else "odd"
    print(f"{cells} cells, at most {modes} {sector} modes through one.")
