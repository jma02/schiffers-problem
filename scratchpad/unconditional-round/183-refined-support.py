"""Certify the radius 43/20 using supporting lines and a weighted spectral count."""

import argparse
from fractions import Fraction as F
from importlib import util
from pathlib import Path

spec = util.spec_from_file_location("hexagon", Path(__file__).with_name("179-radius.py"))
base = util.module_from_spec(spec)
spec.loader.exec_module(base)
jets, grid = base.jets, base.grid
RADIUS = F(43, 20)
FACETS = [
    (1, 0, 1461 / 256),
    (-1, 0, 143 / 32),
    (-5 / 16, 1, 461 / 128),
    (5 / 16, 1, 261 / 64),
    (-3 / 8, 1, 469 / 128),
    (-1 / 2, 1, 495 / 128),
    (3 / 16, 1, 489 / 128),
    (3 / 32, 1, 471 / 128),
    (-1 / 4, 1, 227 / 64),
]


def earlier_guards(index):
    """Return the strict support bounds already available at this step."""
    return [] if index < 3 else grid.reflected(FACETS[:index])


def verify_facet(index, jet_error=0.0):
    return jets.certify_facet(
        RADIUS, FACETS[index], guards=earlier_guards(index), max_depth=15,
        box_limit=650000, jet_error=jet_error,
    )


def verify_spectrum():
    count, cells = grid.cut_count(grid.reflected(FACETS), F(1, 8))
    assert count <= 2
    print(f"{cells} cut cells at h=1/8, at most {count} eigenvalues <= 1.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parts = [str(i) for i in range(len(FACETS))] + ["spectrum"]
    parser.add_argument("part", nargs="?", choices=parts)
    part = parser.parse_args().part
    jets.wall.verify_constants()
    assert jets.far_bound(RADIUS) < F(98250, 100000)
    print("Scattered amplitude below 0.98250 at kr >= 32.", flush=True)
    if part == "spectrum":
        verify_spectrum()
    elif part is not None:
        verify_facet(int(part))
    else:
        for index in range(len(FACETS)):
            verify_facet(index)
        verify_spectrum()
        print(f"Certified one-wave uniqueness for kR <= {RADIUS}.")


if __name__ == "__main__":
    main()
