"""Certify the angular-mean L² gap for the k=6.3 disk and a centered half-radius guard.

Run with Python 3 and python-flint. The workspace's optional bundled wheel is
also supported when compatible with the selected interpreter.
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
    ctx.prec = 100
    k = arb(63) / 10
    z = k / 2
    shift = arb(37) / 20
    gap = arb(95) / 100
    cutoff = 32
    power = arb(0)
    parity_weights = [arb(0), arb(0)]
    disk = []
    metric = []
    for n in range(cutoff):
        j = k.bessel_j(n)
        b = -(acb(0, 1) ** n) * j / acb(j, k.bessel_y(n))
        s = shift - z.bessel_y(n) / z.bessel_j(n)
        assert s > 0
        disk.append(b)
        metric.append(s)
        multiplicity = 1 if n == 0 else 2
        power += multiplicity * abs(b) ** 2
        parity_weights[n % 2] += multiplicity / s

    # The order recurrence carries Y_n < -1 up the tail for both arguments.
    # The first two alternating J_n terms give positivity there, and Sonine's
    # inequality bounds J_n by (x/2)^n/n! on the positive real axis.
    for x in (z, k):
        assert x.bessel_y(cutoff) < x.bessel_y(cutoff - 1) < -1
        assert cutoff > x and x ** 2 < 4 * (cutoff + 1)
    next_factorial = arb.fac_ui(cutoff)
    bessel_tail_ratio = k / (2 * (cutoff + 1))
    power += 2 * ((k / 2) ** cutoff / next_factorial) ** 2 / (1 - bessel_tail_ratio ** 2)
    weight = parity_weights[0].max(parity_weights[1])
    weight += 2 * (z / 2) ** cutoff / next_factorial / (1 - z / (2 * (cutoff + 1)))

    rival_power_root = power.sqrt() + gap / 4
    budget = (shift + (1 + shift ** 2).sqrt()) * rival_power_root ** 2 / 2
    radius = (weight.sqrt() + (weight + 4 * budget).sqrt()) / 2

    # The target ellipse has rows sqrt(2)*(Re b_n, Im b_n), n=6,7.
    # Its support minus the guarded ellipse's support is pi-periodic.
    count = 4096
    step = arb.pi() / count
    midpoint_minimum = None
    for i in range(count):
        angle = step * (i + arb(1) / 2)
        cosine, sine = angle.cos(), angle.sin()
        target = arb(2).sqrt() * abs(disk[6] * cosine + disk[7] * sine)
        guard = radius * (cosine ** 2 / metric[6] + sine ** 2 / metric[7]).sqrt()
        difference = target - guard
        midpoint_minimum = difference if midpoint_minimum is None else midpoint_minimum.min(difference)
    assert metric[6] < metric[7]
    lipschitz = (2 * (abs(disk[6]) ** 2 + abs(disk[7]) ** 2)).sqrt() + radius / metric[6].sqrt()
    minimum = midpoint_minimum - step * lipschitz / 2
    assert minimum > gap / 4
    print(f"Disk power root bound {power.sqrt()}, projected guard radius bound {radius}")
    print(f"Support gap lower bound {minimum}, required {gap / 4}")


if __name__ == "__main__":
    certify()
