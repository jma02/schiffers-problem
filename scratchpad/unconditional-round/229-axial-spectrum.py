"""A positive-capacity axial slit leaves the third eigenvalue unchanged."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
trial = import_module("207-inner-modes")
parity = import_module("205-symmetric-count")


def verify():
    data = Path(__file__).with_name("229-axial-polygon.json")
    upper = [tuple(map(F, row)) for row in json.loads(data.read_text())]
    walls = upper + [(a, -b, c) for a, b, c in upper if b]
    assert len(upper) == 40
    dilation = F(501, 500)
    assert F(1003, 1000) < dilation**2
    assert dilation*F(429, 1000) < F(43, 100)
    assert dilation*F(2231, 1000) > F(223, 100)
    third_lower = 1/dilation**2
    fourth_lower = F(11, 10)/dilation**2
    assert (1-third_lower)*(1+fourth_lower)/(fourth_lower-1) < F(88, 1000)
    for cutoff, h, expected in [(F(1), F(1, 24), [2, 0]),
                                 (F(11, 10), F(1, 16), [2, 1])]:
        counts, cells = parity.count(upper, h, cutoff)
        assert counts == expected
        print(f"{cells} upper cells. Through {cutoff} the parity counts are at most {counts}.")

    points, faces, interior, denom = trial.mesh(walls, None, 32, 32)
    # The first test makes all trials vanish on an open rectangle around the
    # segment [0.43,2.23]. Using closed coordinate boxes may discard extra nodes.
    for case, number, threshold in [("perforated", 2, F(1)), ("upper", 1, F(1003, 1000))]:
        if case == "perforated":
            blocked = set()
            for face in faces:
                xs, ys = zip(*(points[i] for i in face))
                if (F(min(ys), denom) <= F(1, 256) and F(max(ys), denom) >= F(-1, 256)
                    and F(min(xs), denom) <= F(2231, 1000)
                    and F(max(xs), denom) >= F(429, 1000)):
                    blocked.update(face)
        else:
            # The mesh splits precisely along y=0.
            assert all(not (min(points[i][1] for i in f) < 0 < max(points[i][1] for i in f))
                       for f in faces)
            blocked = {i for i, (_, y) in enumerate(points) if y <= 0}
        free = [i for i in range(interior) if i not in blocked]
        free_set = set(free)
        order = free + [i for i in range(len(points)) if i not in free_set]
        remap = {i: j for j, i in enumerate(order)}
        reordered = [points[i] for i in order]
        triangles = [tuple(remap[i] for i in f) for f in faces]
        local = list(trial.local_data(reordered, triangles))
        basis = trial.choose_trials(local, len(free), denom, number)
        trial.verify(local, basis, number, denom, threshold)
        print(f"{case}: {number} independent trials strictly below {threshold} "
              f"on {len(triangles)} rational triangles.")


if __name__ == "__main__":
    verify()
