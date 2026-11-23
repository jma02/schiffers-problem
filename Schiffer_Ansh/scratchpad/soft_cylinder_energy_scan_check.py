"""Check the standing-energy shape derivative and removal of a simple resonance."""

import cmath
import math


def spherical_j(order, radius):
    leading = radius**order / math.prod(range(1, 2 * order + 2, 2))
    term = total = 1.0
    for index in range(1, 100):
        term *= -radius**2 / (2 * index * (2 * order + 2 * index + 1))
        total += term
        if abs(term) < 1e-18:
            break
    return leading * total


def spherical_y(radius, degree):
    values = [-math.cos(radius) / radius]
    values.append(-math.cos(radius) / radius**2 - math.sin(radius) / radius)
    for order in range(1, degree):
        values.append((2 * order + 1) * values[-1] / radius - values[-2])
    return values


def physical_modes(true_radius, degree):
    irregular = spherical_y(true_radius, degree)
    modes = []
    for order in range(degree + 1):
        regular = spherical_j(order, true_radius)
        ratio = regular / complex(regular, irregular[order])
        modes.append((1j ** (order + 1)) * ratio)
    return modes


def scan(radius, modes, selected_phase=None):
    irregular = spherical_y(radius, len(modes) - 1)
    energy = 0.0
    flux = 0.0
    for order, coefficient in enumerate(modes):
        if selected_phase is None:
            modulus_squared = abs(coefficient) ** 2
        else:
            # The selected phase cancels the monopole exactly, including at pi.
            if order == 0:
                continue
            modulus_squared = (selected_phase * coefficient).real ** 2
        regular = spherical_j(order, radius)
        weight = 4 * math.pi * (2 * order + 1) * modulus_squared
        energy -= weight * irregular[order] / regular
        flux += weight / (radius * regular) ** 2
    return energy, flux


def main():
    modes = physical_modes(1.0, 24)
    selected_phase = 1j * cmath.exp(-1j * cmath.phase(modes[0]))
    for radius in (1.0, 2.0, math.pi - 0.002, math.pi + 0.002, 4.0):
        full_energy, _ = scan(radius, modes)
        projected_energy, flux = scan(radius, modes, selected_phase)
        step = 1e-5
        upper = scan(radius + step, modes, selected_phase)[0]
        lower = scan(radius - step, modes, selected_phase)[0]
        relative_error = abs((upper - lower) / (2 * step) + flux) / flux
        print(f"{radius:.8f}  {full_energy: .8f}  {projected_energy: .8f}"
              f"  {flux:.8f}  {relative_error:.2e}")


if __name__ == "__main__":
    main()
