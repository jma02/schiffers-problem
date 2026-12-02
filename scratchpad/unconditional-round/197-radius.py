"""Verify one-wave identification through electrical radius 2.172."""

from argparse import ArgumentParser
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module('187-sliver-radius')
INITIAL = F(21701, 10000)
RADIUS = F(543, 250)
MODES = {3: 'adaptive', 6: 'square', 12: 'adaptive', 18: 'adaptive'}
# Relax six thresholds in the earlier polygon before adding the last three cuts.
INCREMENTS = {4: 1, 5: 1, 6: 2, 7: 2, 10: 1, 18: 1}
FACETS = [(raw/32, ny, (cap + INCREMENTS.get(i, 0))/128)
          for i, (raw, ny, cap) in enumerate(previous.ROWS)]
FACETS.extend([(1, 0, 11/2), (-5/32, 1, 229/64), (0, 1, 463/128)])
MESH = F(1, 28)


def certify_row(i, radius=RADIUS):
    if radius == INITIAL:
        facets = previous.FACETS
        prefix = i
        mode = MODES.get(i, 'expanded')
    else:
        assert radius == RADIUS
        facets = FACETS
        # The last axial cut uses only the first four supports.
        prefix = 4 if i == 19 else i
        mode = 'square'
    guards = previous.energy.grid.reflected(facets[:prefix])
    previous.energy.walls.certify_annulus(radius, facets[i], guards=guards,
                                         ranked=mode, limit=14)


def certify(radius=RADIUS):
    previous.energy.walls.wall.verify_constants()
    assert previous.far.certify_far_guard(radius)
    facets, mesh = (previous.FACETS, previous.MESH) if radius == INITIAL else (FACETS, MESH)
    for i in range(len(facets)):
        certify_row(i, radius)
    grid = previous.energy.grid
    count, cells = grid.cut_count(grid.reflected(facets), mesh)
    assert count <= 2
    print(f'{cells} cut cells at h={mesh}, at most {count} Dirichlet eigenvalues <= 1.')
    print(f'Certified one-wave uniqueness for kR <= {radius}.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('radius', type=F, choices=[INITIAL, RADIUS], nargs='?', default=RADIUS)
    parser.add_argument('--row', type=int)
    args = parser.parse_args()
    if args.row is None:
        certify(args.radius)
    else:
        n = len(previous.FACETS if args.radius == INITIAL else FACETS)
        if not 0 <= args.row < n:
            parser.error(f'row must be between 0 and {n-1}')
        previous.energy.walls.wall.verify_constants()
        certify_row(args.row, args.radius)
