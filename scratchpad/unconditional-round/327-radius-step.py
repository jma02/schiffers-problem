"""Replay outstanding final supports at true radius 2.3675 or 2.368."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
trial = import_module("325-list-two")
intermediate_panels = (38, 39, 40, 85, 97)
fine_panels = (38, 40, 85, 97)
fine_scale = Fraction(4105, 4096)


def replay(index, fine, intermediate, strip, strips):
    wall = trial.wall
    radius = Fraction(296, 125) if fine and not intermediate else Fraction(947, 400)
    scale = fine_scale if fine else Fraction(513, 512)
    wall.RADIUS = wall.previous.RADIUS = radius
    level, face, lo, hi = wall.panels()[index]
    left = Fraction(lo) + (Fraction(hi)-Fraction(lo))*strip/strips
    right = Fraction(lo) + (Fraction(hi)-Fraction(lo))*(strip+1)/strips
    assert Fraction(float(left)) == left and Fraction(float(right)) == right
    return wall.check_piece((level, face, float(left), float(right)), final_scale=scale, prior_enclosure=True,
                            max_depth=18 if fine else 15)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=int, choices=intermediate_panels)
    parser.add_argument("--fine", action="store_true", help="use the slightly larger five-mode enclosure at 2.368")
    parser.add_argument("--intermediate", action="store_true", help="use the fine enclosure at 2.3675")
    parser.add_argument("--spectrum", action="store_true", help="replay the fine-scale spectral count")
    parser.add_argument("--rear-cut", choices=("spectrum", "support"),
                        help="check the alternative enclosure cut at x=-5.75")
    parser.add_argument("--strips", type=int, choices=(1, 2, 4, 8), default=1,
                        help="split each remaining panel into equal dyadic strips")
    parser.add_argument("--jobs", type=int, default=5)
    options = parser.parse_args()
    if options.jobs < 1:
        parser.error("--jobs must be positive")
    if options.rear_cut:
        wall = trial.wall
        cut = (-1, 0, Fraction(23, 4))
        if options.rear_cut == "spectrum":
            rows = [(x, y, Fraction(129,128)*height) for x, y, height in wall.FACETS]
            counts = wall.spectrum.count(rows+[cut], Fraction(1,18), Fraction(1))
            assert counts == ([3, 2], 18449)
            print("Rear-cut enclosure: three even and two odd upper modes on 18449 cells.")
        else:
            wall.previous.configure(True)
            outer = wall.previous.base.reflected(wall.dilated_rows(Fraction(33,32)))
            wall.previous.base.proof.certify_support(wall.RADIUS, (-1, 0, float(cut[2])), outer)
        sys.exit()
    if options.spectrum:
        counts = trial.wall.spectrum.count(trial.wall.FACETS, Fraction(1, 40), fine_scale**2)
        assert counts == ([3, 2], 89756)
        print(f"Fine scale {fine_scale}: {counts}", flush=True)
        sys.exit()
    if options.intermediate and not options.fine:
        parser.error("--intermediate is an override for --fine")
    panels = (38, 85) if options.intermediate else (fine_panels if options.fine else intermediate_panels)
    if options.panel is not None:
        panels = (options.panel,)
    tasks = [(index, strip) for index in panels for strip in range(options.strips)]
    with ProcessPoolExecutor(min(options.jobs, len(tasks))) as pool:
        futures = {pool.submit(replay, index, options.fine, options.intermediate, strip, options.strips): (index, strip)
                   for index, strip in tasks}
        failed = []
        for job in as_completed(futures):
            index, strip = futures[job]
            part = f"{index}" if options.strips == 1 else f"{index} strip {strip+1}/{options.strips}"
            try:
                print(f"PASS {part} on {job.result()} boxes", flush=True)
            except Exception as error:
                print(f"FAIL {part}: {error}", flush=True)
                failed.append(part)
        if failed:
            raise SystemExit(f"Unresolved panels: {sorted(failed)}")
