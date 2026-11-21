"""Bracket the continuation mass of a planar Helmholtz germ in concentric disks."""
from math import pi


def mass_bounds(last_order, radius, convergence_radius=1.0, wavenumber=1.0):
    # Mode m is m! (2/k)^m J_m(kr) exp(im theta) / convergence_radius^m.
    # Orthogonality makes the required continuation mass a sum of radial norms.
    if (wavenumber * radius) ** 2 >= 4:
        raise ValueError("The alternating-series lower estimate requires kR < 2.")
    lower = 0.0
    upper = 0.0
    for order in range(last_order + 1):
        leading_mass = pi * radius**2 * (radius / convergence_radius) ** (2 * order) / (order + 1)
        correction = (wavenumber * radius) ** 2 / (4 * (order + 1))
        lower += leading_mass * (1 - correction) ** 2
        upper += leading_mass
    return lower, upper


if __name__ == "__main__":
    for radius in (0.75, 1.0, 1.25):
        print(f"Trial radius {radius}")
        for last_order in (10, 20, 40, 80):
            lower, upper = mass_bounds(last_order, radius)
            print(f"  through {last_order:2}: {lower:.9g} <= mass <= {upper:.9g}")
    lower_inside, upper_inside = mass_bounds(80, 0.75)
    lower_outside, upper_outside = mass_bounds(80, 1.25)
    assert 0 < lower_inside <= upper_inside < pi * 0.75**2 / (1 - 0.75**2)
    assert lower_outside > 1e12 and lower_outside < upper_outside
