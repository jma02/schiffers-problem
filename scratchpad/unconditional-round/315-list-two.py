"""Check the spectral enlargement margin of the radius-2.367 list polygon."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
enclosure = import_module("231-list-two")
trial = import_module("207-inner-modes")


def proposed_facets():
    rows = []
    for i, (x, y, height) in enumerate(enclosure.FACETS):
        extra = F(1, 64) if i in (2, 4) else 0
        rows.append((x, y, height * F(513, 512) + extra))
    return rows


if __name__ == "__main__":
    for facets, threshold, cells in [
        (enclosure.FACETS, F(5021, 5000)**2, 18169),
        (proposed_facets(), F(1), 18313),
    ]:
        result = enclosure.spectrum.count(facets, F(1, 18), threshold)
        assert result == ([3, 2], cells)
        print(f"Through {threshold}: {result}", flush=True)

    faces = enclosure.previous.base.reflected(enclosure.FACETS)
    points, triangles, interior, denom = trial.mesh(faces, None, 128, 116)
    assert len(triangles) == 118272
    local = list(trial.local_data(points, triangles))
    values = trial.choose_trials(local, interior, denom, 6)
    threshold = F(201, 200)**2
    trial.verify(local, values, 6, denom, threshold)
    print(f"Six modes strictly below {threshold} on {len(triangles)} triangles.")
