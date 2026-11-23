"""Certify a high-index isolated angular-one disk doublet fitting the cubic."""
from pathlib import Path
import sys

for parent in Path(__file__).resolve().parents:
    bundled = parent / ".publication" / "beam-validation-deps"
    if bundled.is_dir():
        sys.path.insert(0, str(bundled))
        break

from flint import arb, ctx


def main():
    ctx.prec = 160
    lo, hi = arb("22.7"), arb("22.8")
    left, right = lo.bessel_j(1), hi.bessel_j(1)
    assert (left > 0 and right < 0) or (left < 0 and right > 0)
    positive_at_lo = left > 0
    for _ in range(70):
        mid = (lo + hi) / 2
        value = mid.bessel_j(1)
        assert value > 0 or value < 0
        if (value > 0) == positive_at_lo:
            lo = mid
        else:
            hi = mid
    bracket = lo.union(hi)
    # J'_1 = (J_0 - J_2)/2. Orders >= 23 have radial Rayleigh
    # quotient strictly above 23^2 on the unit disk.
    assert (bracket.bessel_j(0) - bracket.bessel_j(2)).abs_lower() > 0
    assert all(bracket.bessel_j(m).abs_lower() > 0 for m in range(23) if m != 1)
    grid = [arb(j) / 10 for j in range(1, 228)]
    lower = 0
    for order in range(23):
        values = [x.bessel_j(order) for x in grid]
        assert all(v > 0 or v < 0 for v in values)
        crossings = sum((a > 0) != (b > 0) for a, b in zip(values, values[1:]))
        lower += (1 if order == 0 else 2) * crossings
    print("root", bracket, "cavity radius", bracket/16, "strictly lower modes", lower)
    assert lower >= 100


if __name__ == "__main__":
    main()
