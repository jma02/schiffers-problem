"""One-wave soft-ball monopole inverse, and the larger false trial-energy root."""

import cmath
import math

from soft_cylinder_energy_scan_check import physical_modes, scan


def monopole(radius):
    return (1 - cmath.exp(-2j * radius)) / 2


def inverse_approximants(radius, order, center=2.5):
    measured = monopole(radius)
    reference = monopole(center)
    raw_variable = (1 - 2 * measured) / (1 - 2 * reference) - 1
    raw = center + 0.5j * sum(
        (-1) ** (index + 1) * raw_variable**index / index
        for index in range(1, order + 1)
    )
    phase = (1 - 2 * measured) / (1 - 2 * reference)
    tangent = ((1 - phase) / (1j * (1 + phase))).real
    compressed = tangent / (1 + math.hypot(1, tangent))
    corrected = center + 2 * sum(
        (-1) ** index * compressed ** (2 * index + 1) / (2 * index + 1)
        for index in range(order)
    )
    return abs(raw_variable), abs(compressed), abs(raw - radius), abs(corrected - radius)


def main():
    for radius in (1.0, 1.5, 2.4, math.pi, 3.5, 4.0):
        for order in (8, 32, 128):
            raw, compressed, first, second = inverse_approximants(radius, order)
            print(f"a={radius:.8f} N={order:3d} |raw|={raw:.6f}"
                  f" |z|={compressed:.6f} raw_err={first:.3e} new_err={second:.3e}")
    modes = physical_modes(1.0, 28)
    target = scan(1.0, modes)[0]
    lower, upper = math.pi + 0.001, 4.49
    assert scan(lower, modes)[0] > target > scan(upper, modes)[0]
    for _ in range(52):
        middle = (lower + upper) / 2
        if scan(middle, modes)[0] > target:
            lower = middle
        else:
            upper = middle
    print(f"Physical equivalent energy {target:.12f}, larger scalar match {middle:.12f}")


if __name__ == "__main__":
    main()
