"""Certify the omitted arc, positive taper, and experimental noise tolerances.

Run with Python 3 and python-flint. The optional workspace wheel is supported.
All bounds refer to angular-mean L² and the native planar y normalization.
"""

import sys
from pathlib import Path

try:
    from flint import acb, arb, ctx
except ModuleNotFoundError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / ".publication"
                           / "beam-validation-deps"))
    from flint import acb, arb, ctx


def certify():
    ctx.prec = 128
    k = arb(63) / 10
    epsilon = arb(1) / 10**11
    center = arb(109) / 250
    half_width = arb(3) / 500
    taper = arb(1) / 500
    cutoff = 32
    coefficient = []
    absolute_sum = derivative = squared_norm = arb(0)
    at_center = acb(0)
    for order in range(cutoff):
        j = k.bessel_j(order)
        c = -acb(0, 4) * j / acb(j, k.bessel_y(order))
        coefficient.append(c)
        multiplicity = 2 if order else 1
        at_center += multiplicity * c * (order * center).cos()
        derivative += multiplicity * order * abs(c)
        absolute_sum += multiplicity * abs(c)
        squared_norm += multiplicity * abs(c)**2

    assert k.bessel_y(cutoff) < k.bessel_y(cutoff - 1) < -1
    first = (k / 2)**cutoff / arb.fac_ui(cutoff)
    ratio = k / (2 * (cutoff + 1))
    tail = 8 * first / (1 - ratio)
    derivative += 8 * first * (cutoff / (1 - ratio) + ratio / (1 - ratio)**2)
    disk_norm = squared_norm.sqrt() + tail
    truncation = 2 * sum(abs(c) for c in coefficient[15:]) + tail
    assert abs(at_center) + tail < arb("6.57")
    assert derivative < 139 and truncation < arb("0.000001")
    assert absolute_sum + tail < 39 and disk_norm < arb("10.75")

    true_error = (arb(7).sqrt() * 500000 + k * 7 * 1600) * epsilon
    blind_loss = (abs(at_center) + tail + half_width * derivative) * (
        half_width / arb.pi()).sqrt()
    taper_loss = (1 - (-2 * taper).exp()) * disk_norm
    sigma = true_error + blind_loss + taper_loss + truncation
    gap = arb("0.95") - true_error
    lower = gap * (gap - 2 * sigma)
    noise = 4 * arb("0.005") + 2 * (disk_norm + truncation) * arb("0.002")
    assert true_error < arb("0.000015") and gap > arb("0.94")
    assert sigma < arb("0.367") and lower > arb("0.20")
    assert noise < arb("0.064") and noise < arb("0.10") < lower - noise
    print(f"Disk norm < {disk_norm.upper().str(10)}, boundary error < {true_error.upper().str(10)}")
    print(f"Blind-arc loss < {blind_loss.upper().str(10)}, taper loss < {taper_loss.upper().str(10)}")
    print(f"Total weight error < {sigma.upper().str(10)}, separated reading > {lower.lower().str(10)}")
    print(f"Maximum measurement error < {noise.upper().str(10)}")


if __name__ == "__main__":
    certify()
