"""Replay the planar enclosure tests at true radius 2.368 and unit wavenumber."""

import sys
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import partial
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
proposal = import_module("315-list-two")
wall = proposal.enclosure
wall.FACETS = proposal.proposed_facets()
wall.RADIUS = wall.previous.RADIUS = Fraction(296, 125)


def check_guards():
    wall.previous.base.proof.w.wall.verify_constants()
    assert wall.previous.base.previous.native.previous.far.certify_far_guard(wall.RADIUS)
    wall.previous.pre_enclosure()


def check_spectrum(scale):
    for x, y, height in wall.FACETS:
        assert height > 0
        assert height**2 > wall.RADIUS**2 * (Fraction(x)**2 + Fraction(y)**2)
    counts, cells = wall.spectrum.count(wall.FACETS, Fraction(1, 18), scale**2)
    expected = {Fraction(1): [3, 2], Fraction(513, 512): [3, 2],
                Fraction(33, 32): [4, 2], Fraction(9, 8): [5, 3]}
    assert (counts, cells) == (expected[scale], 18313)
    print(f"Scale {scale}, {cells} upper-half cells, even/odd upper counts {counts}.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    subset = parser.add_mutually_exclusive_group()
    subset.add_argument("--panel", type=int, choices=range(99), metavar="0..98")
    subset.add_argument("--four-candidates", action="store_true")
    subset.add_argument("--six-modes", action="store_true")
    parser.add_argument("--relax-final", action="store_true",
                        help="allow a uniform factor 513/512 on the final enclosure")
    parser.add_argument("--prior-enclosure", action="store_true",
                        help="restrict the stage-3 contact tests to the certified stage-1 enclosure")
    options = parser.parse_args()
    if options.jobs < 1:
        parser.error("--jobs must be positive")
    if options.relax_final and (options.six_modes or options.four_candidates):
        parser.error("--relax-final applies only to final wall panels or the full calculation")
    panels = wall.panels()
    assert len(set(panels)) == len(panels) == 99
    final_scale = Fraction(513, 512) if options.relax_final else Fraction(1)
    check_panel = partial(wall.check_piece, final_scale=final_scale,
                          prior_enclosure=options.prior_enclosure)
    if options.panel is None:
        scale = final_scale
        if options.four_candidates:
            panels = [task for task in panels if task[0] == 0]
            assert len(panels) == 15
            scale = wall.DILATIONS[0]
        elif options.six_modes:
            panels = [task for task in panels if task[0] <= 1]
            assert len(panels) == 34
            scale = wall.DILATIONS[1]
        with ProcessPoolExecutor(options.jobs) as pool:
            guards = pool.submit(check_guards)
            spectrum = pool.submit(check_spectrum, scale)
            boxes = sum(pool.map(check_panel, panels))
            guards.result()
            spectrum.result()
        print(f"All {len(panels)} selected panels passed on {boxes} polar boxes.", flush=True)
    else:
        check_panel(panels[options.panel])
