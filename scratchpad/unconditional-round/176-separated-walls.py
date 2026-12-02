"""Verify the constants and contact margins for separated planar obstacles."""

import argparse
from fractions import Fraction as F
from importlib import util
from pathlib import Path

spec = util.spec_from_file_location("radius", Path(__file__).with_name("179-radius.py"))
radius = util.module_from_spec(spec)
spec.loader.exec_module(radius)
jets = radius.jets
RADIUS, FACETS = radius.RADIUS, radius.FACETS
trace = jets.trace
EPSILON = F(1, 2**20)
SPACING_SUM = F(1, 2**64)


def constants():
    b = F(9, 4)
    rows = trace.bessel_rows(b, 7)
    pi_lo, pi_hi = trace.PI
    for n, row in enumerate(rows):
        (jl, jh), (_, yh) = row
        ql, qh = trace.abs2_bounds(row)
        assert jl > 0 and 2 * (16 * jl - yh) >= F(1 + n, 2) * pi_hi * jh * qh
        assert 4 * 257 <= (256 * (1 + n) * pi_lo * jl) ** 2 * ql
    assert b**2 * trace.abs2_bounds(rows[1])[1] < 16 * trace.abs2_bounds(rows[0])[0]
    assert b + 2 * b**2 / (4 * 9 - b**2) < 3
    assert trace.hankel2_upper(F(1, 4), 3)[3] < 650**2
    assert trace.hankel2_upper(3, 3)[3] < 1
    assert pi_hi / 2 * (4 * (1 + b) + b) < 25
    assert 25 * 650 < 16384 and 25**2 * 6 < 64**2
    assert 153600 * SPACING_SUM < F(1, 2)
    error = (1 + 16384 * 1536) * 204800 * SPACING_SUM
    assert 2 * error < EPSILON
    assert jets.far_bound(RADIUS) + error < 1
    print(
        "Local scattering, near/far kernel, contraction and jet error bounds passed.",
        flush=True,
    )


def facet(index):
    earlier = []
    if index == 3:
        for x, y, cap in FACETS[:3]:
            earlier.append((x, y, cap))
            if y:
                earlier.append((x, -y, cap))
    jets.certify_facet(RADIUS, FACETS[index], guards=earlier, jet_error=float(EPSILON))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", nargs="?", choices=["constants", "0", "1", "2", "3"])
    args = parser.parse_args()
    if args.part is None or args.part == "constants":
        constants()
    if args.part is None:
        for i in range(4):
            facet(i)
    elif args.part != "constants":
        facet(int(args.part))
