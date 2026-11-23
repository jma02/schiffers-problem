"""Quadrature check for positive charges on two different planar graphs."""

import cmath
import math


def run():
    k = 1.7
    radius = math.pi * math.sqrt(2.5) / k
    square_halfwidth = radius / math.sqrt(2)
    tilt = 0.24
    panels = 1200
    samples = []
    projected_moments = [0.0, 0.0]
    total_mass = 0.0
    for j in range(panels):
        y = -radius + 2 * radius * (j + 0.5) / panels
        z = radius - abs(y)
        transverse = (2 * abs(y) - radius) / math.sqrt(2)
        angle = math.pi * transverse / (2 * square_halfwidth)
        density = math.pi / square_halfwidth * math.cos(angle) * (1 - math.sin(angle))
        mass = density * math.sqrt(2) * 2 * radius / panels
        total_mass += mass
        pair = []
        for i, height in enumerate((z, -z)):
            x1 = y * math.cos(tilt) - height * math.sin(tilt)
            x2 = y * math.sin(tilt) + height * math.cos(tilt)
            pair.append((x1, x2))
            projected_moments[i] += mass * x1
        samples.append((mass, pair))

    largest_relative_residual = 0.0
    for j in range(32):
        theta = 2 * math.pi * j / 32
        omega = (math.cos(theta), math.sin(theta))
        readings = []
        for i in range(2):
            values = []
            for mass, xy in samples:
                x1, x2 = xy[i]
                values.append(mass * cmath.exp(-1j * k * (omega[0] * x1 + omega[1] * x2)))
            readings.append(sum(values))
        largest_relative_residual = max(largest_relative_residual,
                                        abs(readings[0] - readings[1]) / total_mass)
    centers = [moment / total_mass for moment in projected_moments]
    print(f"32-angle relative Ewald mismatch {largest_relative_residual:.5g}")
    print(f"projected centers of mass {centers[0]:.5g}, {centers[1]:.5g}")
    assert largest_relative_residual < 1e-5 and centers[1] - centers[0] > 0.3


if __name__ == "__main__":
    run()
