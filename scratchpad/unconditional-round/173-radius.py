"""Certify one-plane identification for all planar soft obstacles with kR <= 2.10."""

from fractions import Fraction as F
from importlib import util
from pathlib import Path

spec = util.spec_from_file_location("jets", Path(__file__).with_name("172-jet-cert.py"))
jets = util.module_from_spec(spec)
spec.loader.exec_module(jets)

RADIUS = F(21, 10)
FACETS = [(1, 0, 5.5), (-1, 0, 4.375), (-5 / 16, 1, 111 / 32), (5 / 16, 1, 127 / 32)]
MESH = F(1, 16)


def certify():
    jets.wall.verify_constants()
    far = jets.far_bound(RADIUS)
    assert far < F(94091, 100000)
    print("Scattered amplitude below 0.94091 for kr >= 32.", flush=True)
    guards = []
    for index, facet in enumerate(FACETS):
        jets.certify_facet(RADIUS, facet, guards=guards if index == 3 else ())
        x, y, edge = facet
        guards.append((x, y, edge))
        if y:
            guards.append((x, -y, edge))
    count, cells = jets.wall.load_file("163-grid").polygon_count(guards, MESH)
    assert count == 2
    print(
        f"{cells} cells at spacing {MESH}, at most {count} Dirichlet eigenvalues <= 1."
    )
    print(f"Certified one-wave uniqueness for kR <= {RADIUS}.")


if __name__ == "__main__":
    certify()
