"""Retain the fitted central wall and allow the whole preliminary polygon at both ends."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
curve = import_module("296-fitted-curve")
lifts = import_module("281-local-lifts")

GRID = 48
LEFT, RIGHT = F(-15, 4), F(23, 4)
THRESHOLD = F(65537, 65536)
LIFT = F(1, 2048)


def verify():
    inner_rows = curve.facets()
    outer_rows = [(u, v, curve.wall.WIDE * h) for u, v, h in curve.wall.guard.ORIGINAL_ROWS()]
    assert set(outer_rows) <= set(inner_rows)
    outer_left = max(-h for u, v, h in outer_rows if (u, v) == (-1, 0))
    outer_right = min(h for u, v, h in outer_rows if (u, v) == (1, 0))
    assert (outer_left, outer_right) == (F(-2596815, 524288), F(3224715, 524288))
    assert outer_left < curve.LEFT < LEFT < RIGHT < curve.RIGHT < outer_right
    assert (GRID * LEFT).denominator == (GRID * RIGHT).denominator == 1
    assert curve.graph(curve.RIGHT)[0] > F(8, 5)

    even_and_odd, coarse_cells = lifts.spectral.count(outer_rows, F(1, 12), THRESHOLD)
    assert (even_and_odd, coarse_cells) == ([2, 1], 5243)
    print(f"Outer parity counts through {THRESHOLD}: {even_and_odd} ({coarse_cells} upper cells).")
    with patch.object(lifts.joined, "LEFT", outer_left), patch.object(lifts, "RIGHT", outer_right):
        def upper_cells(rows):
            with patch.object(lifts.joined, "rows", lambda *_: rows):
                # The memoized variant is keyed on the lift, not on the supplied rows.
                return lifts.moments.__wrapped__(F(0), GRID)

        outer = upper_cells(outer_rows)
        fixed = set(outer_rows)
        for height, expected_cells in [(F(0), 70983), (LIFT, 70995)]:
            # The first two rows fix the old axial span. The next block is W.
            split = 2 + len(outer_rows)
            assert set(inner_rows[2:split]) == fixed
            assert all(v == 1 for _, v, _ in inner_rows[split:])
            raised = inner_rows[:split] + [(u, v, h + height) for u, v, h in inner_rows[split:]]
            central = upper_cells(raised)
            cells = {p: value for p, value in central.items() if GRID * LEFT <= p[0] < GRID * RIGHT}
            cells.update((p, value) for p, value in outer.items() if not GRID * LEFT <= p[0] < GRID * RIGHT)
            assert len(cells) == expected_cells
            witness = lifts.positive_odd(dict(sorted(cells.items())), GRID, THRESHOLD)
            assert witness and witness[1] > 0
            print(f"Stepped odd certificate at lift {height}: {witness} ({len(cells)} upper cells).")
    print(f"Central slab [{LEFT}, {RIGHT}], third eigenvalue strictly above {THRESHOLD}.")


if __name__ == "__main__":
    verify()
