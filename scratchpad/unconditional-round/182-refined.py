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
        [689, 554, 466, 520, 473, 497, 489, 473, 460, 462, 468, 513],
        F(1, 12),
    ),
}


# The last five supports continue after the twelve directions shared with
# the smaller radii. Two of those directions receive a tighter bound.
NORMALS_217 = [
    *NORMALS,
    (1 / 4, 1),
    (-5 / 16, 1),
    (3 / 16, 1),
    (-5 / 8, 1),
    (-11 / 16, 1),
]
CAPS_217 = [
    718,
    554,
    468,
    521,
    474,
    498,
    490,
    473,
    461,
    462,
    467,
    513,
    503,
    465,
    489,
    530,
    548,
]


def ordered_217(short):
    a = F(217, 100)
    energy.walls.wall.verify_constants()
    assert energy.load("184-far-guard").certify_far_guard(a)
    guards = []
    for i, ((nx, ny), cap) in enumerate(
        zip(NORMALS_217, CAPS_217[:3] if short else CAPS_217)
    ):
        facet = (nx, ny, cap / 128)
        if i == 3:
            wide = (nx, ny, 131 / 32)
            energy.walls.certify_annulus(a, wide, guards=guards, ranked="adaptive")
            energy.walls.certify_annulus(
                a, facet, guards=guards + energy.grid.reflected([wide]), ranked="square"
            )
        else:
            energy.walls.certify_annulus(a, facet, guards=guards, ranked="expanded")
        guards.extend(energy.grid.reflected([facet]))
    mesh = F(1, 4) if short else F(1, 16)
    count, cells = energy.grid.cut_count(guards, mesh)
    assert count <= (3 if short else 2)
    print(f"{cells} cut cells at h={mesh}, at most {count} Dirichlet eigenvalues <= 1.")
    conclusion = "list length at most two" if short else "uniqueness"
    print(f"Certified one-wave {conclusion} for kR <= {a}.")


def first_three():
    ordered_217(short=True)


def certify(a, wide_front=False):
    if a == F(217, 100):
        assert not wide_front
        return energy.load("187-sliver-radius").certify()
    energy.walls.wall.verify_constants()
    caps, mesh = CASES[a]
    if wide_front:
        assert a == F(433, 200)
        caps = [704, *caps[1:]]
        mesh = F(1, 16)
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
        if wide_front and guards:
            # The two open strips overlap. Their common seam lies inside the
            # already certified first support; each test retains the previous
            # nonaxial guards and the previous rear axial bound.
            core = [(1, 0, 689 / 128)] + guards[1:]
            added = guards[:1] + [(-1, 0, -43 / 8)] + guards[1:]
            energy.walls.certify(a, facet, guards=core, ranked=True)
            energy.walls.certify(a, facet, guards=added, ranked=True)
        else:
            energy.walls.certify(
                a,
                facet,
                guards=guards,
                ranked="deep" if a == F(433, 200) and not guards else True,
            )
        guards.extend(energy.grid.reflected([facet]))
    count, cells = energy.grid.cut_count(guards, mesh)
    assert count <= 2
    print(f"{cells} cut cells at h={mesh}, at most {count} Dirichlet eigenvalues <= 1.")
    print(f"Certified one-wave uniqueness for kR <= {a}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "radius", type=F, nargs="?", default=F(217, 100), choices=[*CASES, F(217, 100)]
    )
    parser.add_argument(
        "--wide-front",
        action="store_true",
        help="check the separate widened-front 2.165 certificate",
    )
    parser.add_argument(
        "--first-three",
        action="store_true",
        help="check the four-sided list-length bound at 2.17",
    )
    parser.add_argument(
        "--seventeen-stages",
        action="store_true",
        help="use the 17-stage support chain at 2.17",
    )
    args = parser.parse_args()
    if args.seventeen_stages and (
        args.radius != F(217, 100) or args.first_three or args.wide_front
    ):
        parser.error(
            "the 17-stage check requires radius 2.17 and its own replay option"
        )
    if args.wide_front and args.radius != F(433, 200):
        parser.error("the widened-front check requires radius 2.165")
    if args.first_three:
        if args.radius != F(217, 100) or args.wide_front:
            parser.error("the four-sided check requires radius 2.17")
        first_three()
    elif args.seventeen_stages:
        ordered_217(short=False)
    else:
        certify(args.radius, wide_front=args.wide_front)
