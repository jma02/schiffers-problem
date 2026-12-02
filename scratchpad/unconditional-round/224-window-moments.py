"""A finite measured Fourier band forces a large pressure in a missing arc."""

import sys
from fractions import Fraction as F
from importlib import import_module
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
trace = import_module("162-trace")
from soft_disk_cert_ia import Cx, Iv, const


def interval(bounds):
    return Iv(const(bounds[0]).lo, const(bounds[1]).hi)


def hankel_rows(radius, order):
    return [Cx(interval(j), interval(y)) for j, y in trace.bessel_rows(radius, order)]


def verify():
    trace.verify_constants()
    a = hankel_rows(F(1), 48)
    b = hankel_rows(F(3), 48)
    # Pressure Fourier coefficients for the unit sound-soft disk at r=3.
    modes = [
        (Cx(bn.re) - bn * (Cx(an.re) / an)).timesi(n)
        for n, (an, bn) in enumerate(zip(a, b))
    ]
    for m in (8, 16, 24, 32, 48):
        central = comb(2 * m, m)
        value = Cx(Iv(0))
        for n in range(m + 1):
            weight = F((-1) ** n * (1 + (n > 0)) * comb(2 * m, m + n), central)
            value = value + modes[n] * const(weight)
        mass = const(F(central, 4**m))
        # Normalized arclength of |theta| <= 1/4 equals 1/(4 pi).
        factor = (Iv(value.abslo()) - const(F(1, 4))) * mass * 4 * interval(trace.PI)
        assert factor.lo > 1
        print(
            f"M={m}, missing-arc pressure exceeds {int(F(float(factor.lo)) * 1000) / 1000:.3f} times 2^{6 * m}."
        )


if __name__ == "__main__":
    verify()
