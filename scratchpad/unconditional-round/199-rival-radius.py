"""Certify a lower bound on the enclosing radius of a second matching obstacle."""

import argparse
from fractions import Fraction as F
from importlib import util
from pathlib import Path


def load_cut_cells():
    path = Path(__file__).with_name("178-cut-cells.py")
    spec = util.spec_from_file_location("cut_cells", path)
    module = util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def hull_rows(small, large, subdivisions):
    """Tangent disks centered at (small+large,0) and (0,0), with rational unit normals."""
    if not (0 < small <= large and subdivisions >= 1):
        raise ValueError("positive ordered radii and subdivisions are required")
    directions = set()
    for j in range(subdivisions + 1):
        u = subdivisions**2 - j**2
        v = 2 * subdivisions * j
        norm = subdivisions**2 + j**2
        for sign_x in (-1, 1):
            for sign_y in (-1, 1):
                directions.add((F(sign_x * u, norm), F(sign_y * v, norm)))
    return [(x, y, max(large, small + (large + small) * x)) for x, y in sorted(directions)]


def certify(small, large, subdivisions, h):
    rows = hull_rows(small, large, subdivisions)
    count, cells = load_cut_cells().cut_count(rows, h)
    print(f"disk radii {small}, {large}; {len(rows)} supports; grid {h}; {cells} cells; count <= {count}", flush=True)
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=F, default=F(233, 100))
    parser.add_argument("--rival", type=F, default=F(18, 5))
    parser.add_argument("--subdivisions", type=int, default=10)
    parser.add_argument("--h", type=F, default=F(1, 10))
    args = parser.parse_args()
    if certify(args.native, args.rival, args.subdivisions, args.h) > 2:
        raise SystemExit("grid did not exclude a third eigenvalue")
