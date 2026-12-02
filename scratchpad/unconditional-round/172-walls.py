"""Run the pressure, curvature, and polygon spectrum certificates together."""

import argparse
from fractions import Fraction as F
from importlib import util
from pathlib import Path

spec = util.spec_from_file_location("jets", Path(__file__).with_name("172-jet-cert.py"))
jets = util.module_from_spec(spec)
spec.loader.exec_module(jets)

# Each oblique upper supporting line also represents its reflection about the wave axis.
LAYOUTS = {
    F(2): (
        [(1, 0, 5.5), (-1, 0, 4.75), (0.25, 1, 253 / 64)],
        [(-0.375, 1, 103 / 32)],
    ),
    F(41, 20): (
        [(1, 0, 5.625), (-1, 0, 4.5), (0.25, 1, 3.8125)],
        [(-0.375, 1, 3.375)],
    ),
}


def certify(a):
    curvature_facets, tangent_facets = LAYOUTS[a]
    wall = jets.wall
    wall.verify_constants()
    rows, _ = wall.trace.trace_data(
        a, wall.MULTIPLIERS, radius=F(5, 2), order=wall.ORDER
    )
    anchors = tuple(F(i, 8) for i in range(20, 33)) + tuple(map(F, (6, 8, 12, 16)))
    tails = [
        (
            float(r),
            {
                key: wall.Iv(0, wall.const(x).hi)
                for key, x in wall.trace.tail_bounds(a, r, wall.ORDER).items()
            },
        )
        for r in anchors
    ]
    far = wall.trace.far_bound(a, jets.LAM, radius=F(32), order=wall.ORDER)
    assert far < 1
    print(
        f"Scattered amplitude for kr >= 32 is below {(100000 * far).__ceil__()}/100000.",
        flush=True,
    )
    for facet in tangent_facets:
        wall.certify_facet(rows, tails, facet)
    for facet in curvature_facets:
        jets.certify_facet(a, facet)
    facets = [
        (F(nx), F(sign * ny), F(edge))
        for nx, ny, edge in curvature_facets + tangent_facets
        for sign in ((1, -1) if ny else (1,))
    ]
    mesh = F(1, 8) if a == F(41, 20) else F(1, 12)
    count, cells = wall.load_file("163-grid").polygon_count(facets, mesh)
    assert count <= 2
    print(
        f"{cells} covering cells. At most {count} Dirichlet eigenvalues at or below one."
    )
    print(f"Certified one-wave uniqueness for kR <= {a}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("radius", nargs="?", default=F(41, 20), type=F, choices=LAYOUTS)
    certify(parser.parse_args().radius)
