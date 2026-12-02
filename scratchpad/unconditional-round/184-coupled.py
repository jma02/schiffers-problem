"""Physical guards and the clipped spectral count for the two-contact test."""
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
jets = import_module("172-jet-cert")
grid = import_module("178-cut-cells")
RADIUS = F(43, 20)
OBLIQUE = [(-5,236), (5,268), (-8,256), (-4,232), (4,260), (0,238),
           (2,247), (-10,271), (-2,235), (6,281), (-12,293)]
FACETS = [(1, 0, 23/4), (-1, 0, 145/32)] + [(i/16, 1, j/64) for i,j in OBLIQUE]
STAGES = [
    ([2], []),
    ([0, 4, 5, 6], [2]),
    ([3, 7, 8, 9, 10, 11, 12], [0, 2, 4, 5, 6]),
    ([1], [0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]),
]


def certify_guards():
    jets.wall.verify_constants()
    jets.LAM = tuple(sorted(set(jets.LAM) | {F(61,16), F(31,8), F(17,4), F(9,2)}))
    far = jets.far_bound(RADIUS)
    assert far < F(983,1000)
    print(f"Scattered modulus below 0.983 for r >= 32.", flush=True)
    done = set()
    for targets, parents in STAGES:
        assert set(parents) <= done
        guards = grid.reflected([FACETS[i] for i in parents])
        for i in targets:
            jets.certify_facet(RADIUS, FACETS[i], guards=guards, max_depth=12,
                               box_limit=250000)
            done.add(i)
    assert done == set(range(len(FACETS)))


def certify_clip():
    guards = grid.reflected(FACETS)
    count, cells = grid.cut_count(guards + [(F(5,8), 1, F(73,16))], F(1,8))
    assert count <= 2 and cells == 3818
    print(f"Clipped polygon: at most {count} eigenvalues <= 1 ({cells} cells).")


if __name__ == "__main__":
    if sys.argv[1:] != ["--clip-only"]:
        certify_guards()
    certify_clip()
