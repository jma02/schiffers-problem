"""Certify unrestricted single-plane identification for a native disk of radius 17/(8k)."""

from fractions import Fraction as F
from importlib import util
from pathlib import Path


def load(stem):
    spec = util.spec_from_file_location(stem, Path(__file__).with_name(stem + ".py"))
    module = util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


jets = load("172-jet-cert")
grid = load("178-cut-cells")
RADIUS = F(17, 8)
FACETS = [
    (1, 0, 89 / 16),
    (-1, 0, 71 / 16),
    (-5 / 16, 1, 113 / 32),
    (5 / 16, 1, 129 / 32),
]


def certify(radius=RADIUS, far_limit=1):
    jets.wall.verify_constants()
    far = jets.far_bound(radius)
    assert far < far_limit <= 1
    print(
        f"Scattered amplitude below {(far * 100000).__ceil__()}/100000 for kr >= 32.",
        flush=True,
    )
    guards = []
    for index, facet in enumerate(FACETS):
        jets.certify_facet(radius, facet, guards=guards if index == 3 else ())
        guards.extend(grid.reflected([facet]))
    count, cells = grid.cut_count(guards, F(1, 8))
    assert count <= 2
    print(
        f"{cells} cut cells at spacing 1/8, at most {count} Dirichlet eigenvalues <= 1."
    )
    print(f"Certified one-wave uniqueness for kR <= {radius}.")


if __name__ == "__main__":
    certify()
