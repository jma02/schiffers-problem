"""At most two matching planar sound-soft solids for native kR <= 2.30."""
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
walls = import_module("182-real-jets")
jets = import_module("172-jet-cert")
outer = import_module("184-far-guard")
grid = import_module("178-cut-cells")
RADIUS = F(23, 10)
RIGHT = (1, 0, 59/8)
LEFT = (-1, 0, 55/8)
HORIZONTAL = (0, 1, 37/8)
REAR = (-3/8, 1, 39/8)
FRONT = (1/4, 1, 39/8)
MIDDLE = [(-3/16, 1, 71/16), (1/8, 1, 75/16)]
FINAL_RIGHT = (1, 0, 57/8)
FINAL_REAR = (-3/8, 1, 37/8)


def rectangle():
    """Shorter three-support proof for radius 2.27."""
    radius = F(227, 100)
    walls.wall.verify_constants()
    assert outer.certify_far_guard(radius)
    for facet in (RIGHT, (-1, 0, 21/4), HORIZONTAL):
        walls.certify_annulus(radius, facet, ranked="adaptive")
    width, height = F(101, 8), F(37, 4)
    pi2_lower = walls.trace.PI[0]**2
    for m, n in ((4, 1), (3, 2), (1, 3)):
        assert pi2_lower * ((m/width)**2 + (n/height)**2) > 1
    print("At most two obstacles match when kR <= 2.27 (rectangle).")


def certify():
    walls.wall.verify_constants()
    assert outer.certify_far_guard(RADIUS)
    walls.certify_annulus(RADIUS, HORIZONTAL, ranked="adaptive")
    multipliers = tuple(sorted(set(jets.LAM) | set(map(F, (9, 11, 14, 18, 28, 36, 64)))))
    stages = [
        ([RIGHT, REAR], []),
        ([LEFT], [HORIZONTAL, REAR]),
        ([FRONT], [HORIZONTAL, RIGHT]),
        (MIDDLE, [HORIZONTAL, REAR, FRONT]),
        ([FINAL_RIGHT, FINAL_REAR], [HORIZONTAL, RIGHT, *MIDDLE]),
    ]
    done = {HORIZONTAL}
    for targets, previous in stages:
        assert set(previous) <= done
        guards = grid.reflected(previous)
        for facet in targets:
            jets.certify_annulus(RADIUS, facet, guards=guards, max_depth=12,
                                 box_limit=250000, multipliers=multipliers)
            done.add(facet)
    final = [FINAL_RIGHT, LEFT, HORIZONTAL, FINAL_REAR, FRONT]
    assert set(final) <= done
    count, cells = grid.cut_count(grid.reflected(final), F(1,8))
    assert count <= 5 and cells == 6670
    print(f"{cells} cells enclose at most {count} eigenvalues through one.")
    print("At most two matching obstacles when kR <= 2.30.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--rectangle"]:
        rectangle()
    elif not sys.argv[1:]:
        certify()
    else:
        raise SystemExit("Use --rectangle for the shorter radius-2.27 proof.")
