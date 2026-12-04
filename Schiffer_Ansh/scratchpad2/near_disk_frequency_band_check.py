"""Verify one plane wave on the whole band |k-129/20| <= 1e-6.

Requires python-flint. Run from this file's directory or by its full path.
"""

from contextlib import redirect_stdout
from io import StringIO

from flint import arb, ctx

import near_disk_exterior_check
import winding_example_check


def main():
    ctx.prec = 160
    center = arb(129) / 20
    width = arb(1) / 10**6
    pieces = 16
    near_disk_exterior_check.main()
    for i in range(pieces):
        lo = center - width + 2 * width * i / pieces
        hi = center - width + 2 * width * (i + 1) / pieces
        k = lo.union(hi)
        assert k > 6 and k < 7
        with redirect_stdout(StringIO()):
            winding_example_check.main(wavenumber=k)
    print(f"Fourteen conormal signs and both spectral bounds passed on {pieces} frequency intervals.")

    radius = 11
    s = arb(7) / 2
    total_slope = radius + (1 + 2 * (radius + 1)) + 2 * s.exp() * (radius + 2 + 3 * s / 6)
    assert total_slope < 1100
    eps = arb(1) / 10**10
    correction = (arb(7).sqrt() * 500000 + 7 * 7 * 1600) * eps / 4
    assert correction < arb("0.00004")
    error = 1100 * width + correction
    assert arb("0.002") - error > arb("0.00085")
    assert arb("0.1") - error > arb("0.0988")
    assert arb("0.96") + error < arb("0.962")
    assert (5 * arb.pi() / 2)**2 - arb(1) / 4 > (center + width)**2
    print("All 25 circles, the transverse path, and the exterior remain zero-free throughout the band.")


if __name__ == "__main__":
    main()
