"""Verify successively refined support polygons using the two real trace energies."""

from argparse import ArgumentParser
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

spec = spec_from_file_location("energy", Path(__file__).with_name("182-radius.py"))
energy = module_from_spec(spec)
spec.loader.exec_module(energy)
NORMALS = [
    (1, 0),
    (-1, 0),
    (-5 / 16, 1),
    (5 / 16, 1),
    (-3 / 8, 1),
    (-1 / 2, 1),
    (3 / 16, 1),
    (3 / 32, 1),
    (-1 / 4, 1),
    (-9 / 32, 1),
    (-11 / 32, 1),
    (-9 / 16, 1),
]
# All support thresholds have denominator 128.
CASES = {
    F(54, 25): ([686, 552, 464, 519, 471, 495, 488, 472], F(1, 8)),
    F(433, 200): (
        [704, 554, 466, 520, 473, 497, 489, 473, 460, 462, 468, 513],
        F(1, 16),
    ),
}


def certify(a):
    energy.walls.wall.verify_constants()
    caps, mesh = CASES[a]
    assert len(caps) <= len(NORMALS)
    far = energy.walls.jets.far_bound(a)
    assert far < 1
    print(
        f"Scattered amplitude below {(far * 100000).__ceil__()}/100000 at kr >= 32.",
        flush=True,
    )
    guards = []
    for (nx, ny), cap in zip(NORMALS, caps):
        facet = (nx, ny, cap / 128)
        if a == F(433, 200) and guards:
            # The two open strips overlap. Their common seam lies inside the
            # already certified first support; each test retains the previous
            # nonaxial guards and the previous rear axial bound.
            core = [(1, 0, 689 / 128)] + guards[1:]
            added = guards[:1] + [(-1, 0, -43 / 8)] + guards[1:]
            energy.walls.certify(a, facet, guards=core, ranked=True)
            energy.walls.certify(a, facet, guards=added, ranked=True)
        else:
            energy.walls.certify(
                a, facet, guards=guards, ranked="deep" if a == F(433, 200) else True
            )
        guards.extend(energy.grid.reflected([facet]))
    count, cells = energy.grid.cut_count(guards, mesh)
    assert count <= 2
    print(f"{cells} cut cells at h={mesh}, at most {count} Dirichlet eigenvalues <= 1.")
    print(f"Certified one-wave uniqueness for kR <= {a}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("radius", type=F, nargs="?", default=F(433, 200), choices=CASES)
    certify(parser.parse_args().radius)
