"""Check the spectral cost of lifting the limiting comparison arc for 2.22."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("216-curved-graph")
LEFT, RIGHT = previous.CUTS[68:70]
MID, HEIGHT, SLOPE, SECOND, _, _ = previous.panel(68)
LIFT = F(1, 32)


def support_on_arc(nx, ny):
    """Largest value of nx*x + ny*(Y(x)+LIFT) on this closed panel."""
    assert ny > 0 and SECOND < 0
    stationary = MID - (SLOPE + nx / ny) / SECOND
    x = max(LEFT, min(RIGHT, stationary))
    return nx * x + ny * (previous.graph(x)[0] + LIFT)


def certify():
    assert (LEFT, RIGHT) == (F(69, 32), F(9, 4))
    for nx, ny, cap in previous.COARSE:
        if ny:
            assert support_on_arc(nx, ny) <= cap
        else:
            assert max(nx * LEFT, nx * RIGHT) <= cap
    for reduction in (F(0), F(1, 512), F(1, 256)):
        rows = list(previous.COARSE)
        for nx, ny, old_cap in previous.tangent_rows():
            cap = max(old_cap - reduction, support_on_arc(nx, ny))
            rows.append((nx, ny, cap))
        assert all(
            c > 0 and c * c > F(111, 50) ** 2 * (a * a + b * b) for a, b, c in rows
        )
        counts, cells = previous.poly.spectrum.count(rows, F(1, 24))
        print(f"reduction {reduction}, {cells} upper cells, count bounds {counts}.")
        if reduction == F(1, 256):
            assert (counts, cells) == ([2, 0], 16872)


if __name__ == "__main__":
    certify()
