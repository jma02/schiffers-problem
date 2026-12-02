"""Certify the prescribed-plane identification radius 43/(20k)."""

from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path


def load(stem):
    spec = spec_from_file_location(stem, Path(__file__).with_name(stem + ".py"))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


walls = load("182-real-jets")
grid = load("178-cut-cells")
RADIUS = F(43, 20)
AXIAL = [(1, 0, 43 / 8), (-1, 0, 69 / 16)]
REAR = [(-5 / 16, 1, 115 / 32), (-3 / 8, 1, 117 / 32)]
FRONT = [(3 / 16, 1, 247 / 64), (5 / 16, 1, 257 / 64)]


def certify(radius=RADIUS):
    walls.wall.verify_constants()
    far = walls.jets.far_bound(radius)
    assert far < 1
    print(
        f"Scattered amplitude below {(far * 100000).__ceil__()}/100000 at kr >= 32.",
        flush=True,
    )
    for facet in AXIAL:
        walls.certify(radius, facet, ranked=True)
    for facet in REAR:
        walls.certify(radius, facet, guards=AXIAL, ranked=True)
    for facet in FRONT:
        walls.certify(
            radius, facet, guards=AXIAL + grid.reflected(REAR[:1]), ranked=True
        )
    polygon = grid.reflected(AXIAL + REAR + FRONT)
    count, n = grid.cut_count(polygon, F(1, 12))
    assert count <= 2
    print(f"{n} cut cells at h=1/12; at most {count} Dirichlet eigenvalues <= 1.")
    print(f"Certified one-wave uniqueness for kR <= {radius}.")


if __name__ == "__main__":
    certify()
