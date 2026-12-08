"""Verify three fixed cap directions for a component with five low modes."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
grid = import_module("178-cut-cells")
enclosure = import_module("231-list-two")
scale = F(1025, 1024)
guard = [(F(x), F(y), F(c) * scale) for x, y, c in grid.reflected(enclosure.FACETS)]

# A row gives the retained half-plane, the expected cut-cell result,
# the inset cap plane, and the claimed lower bound for its area.
cuts = [
    (0, 1, F(53, 20), (4, 3420), F(5, 2), F(99, 10**6)),
    (0, -1, F(53, 20), (4, 3420), F(5, 2), F(99, 10**6)),
    (1, 0, F(9, 2), (4, 3212), F(22, 5), F(44, 10**6)),
    (1, 0, F(4), (3, 3056), F(31, 10), F(4, 1000)),
]

if __name__ == "__main__":
    for a, b, height, expected, inset, claimed in cuts:
        count, cells = grid.cut_count(guard + [(a, b, height * scale)], F(1, 6))
        assert (count, cells) == expected
        width = height - inset
        area = (5 - count) * 4 * F(31415, 10000) * (scale**2 - scale)
        area /= F(2719, 1000) * scale * (scale**2 + 1 / width**2)
        assert area > claimed
        print(f"{(a, b)} at {height}: {cells} cells, count <= {count}, "
              f"area above {inset} > {claimed}")
