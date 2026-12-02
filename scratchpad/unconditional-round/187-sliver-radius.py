"""Verify single-plane-wave identification when the native disk has kR <= 217/100."""

from argparse import ArgumentParser
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path


def load(name):
    spec = spec_from_file_location(name, Path(__file__).with_name(name + '.py'))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


energy = load('182-radius')
far = load('184-far-guard')
RADIUS = F(217, 100)
# An oblique row also excludes its reflection across the incident axis.
# The components of the normal are (column 1 / 32, column 2).
# Each support threshold is column 3 / 128.
ROWS = [
    (32, 0, 718), (-32, 0, 554), (-10, 1, 468), (10, 1, 524),
    (-12, 1, 474), (-16, 1, 498), (6, 1, 490), (3, 1, 473),
    (-8, 1, 461), (-9, 1, 462), (-11, 1, 467), (-18, 1, 513),
    (8, 1, 505), (-10, 1, 465), (-20, 1, 530), (-22, 1, 548),
    (-24, 1, 567), (-32, 1, 657), (-2, 1, 458),
]
FACETS = [(a / 32, b, c / 128) for a, b, c in ROWS]
MESH = F(1, 13)


def certify_row(i):
    facet = FACETS[i]
    guards = energy.grid.reflected(FACETS[:i])
    modes = {3: 'adaptive', 6: 'square', 12: 'adaptive', 18: 'adaptive'}
    rank = modes.get(i, 'expanded')
    energy.walls.certify_annulus(RADIUS, facet, guards=guards, ranked=rank)


def certify():
    energy.walls.wall.verify_constants()
    assert far.certify_far_guard(RADIUS)
    for i in range(len(FACETS)):
        certify_row(i)
    count, cells = energy.grid.cut_count(energy.grid.reflected(FACETS), MESH)
    assert count <= 2
    print(f'{cells} cut cells at h={MESH}, at most {count} Dirichlet eigenvalues <= 1.')
    print(f'Certified one-wave uniqueness for kR <= {RADIUS}.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--row', type=int, choices=range(len(FACETS)))
    row = parser.parse_args().row
    if row is None:
        certify()
    else:
        energy.walls.wall.verify_constants()
        certify_row(row)
