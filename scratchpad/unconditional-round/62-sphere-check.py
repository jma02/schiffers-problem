"""Check the upstream small-sphere derivative for two Dirichlet spheres.

k=1, unit incident plane exp(i*z), and scattered wave exp(i*r)*F/r.
The full-sphere L2 norm uses ordinary surface area. Run with NumPy and SciPy:

    python scratchpad/unconditional-round/62-sphere-check.py
"""

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import roots_legendre, spherical_jn, spherical_yn


PRIMARY_RADII = (0.7, 1.3)
DISTANCES = (8.0, 20.0, 60.0, 150.0, 500.0)
SATELLITE_RADII = (0.02, 0.005, 0.001)


def hankel(order, radius):
    return spherical_jn(order, radius) + 1j * spherical_yn(order, radius)


def scattering_ratios(radius, order):
    return spherical_jn(order, radius) / hankel(order, radius)


def reference_far_coefficients(radius, order):
    return 1j * (2 * order + 1) * scattering_ratios(radius, order)


def first_variation(distance, cutoff):
    """Pair -U_j(-r*z,+z) U_j(-r*z,-omega) with the reference difference."""
    order = np.arange(cutoff + 1)
    left, right = PRIMARY_RADII
    residual = reference_far_coefficients(left, order) - reference_far_coefficients(
        right, order
    )
    energy = 4 * np.pi * np.sum(np.abs(residual) ** 2 / (2 * order + 1))
    radial = hankel(order, distance)
    regular = spherical_jn(order, distance)

    def pairing(radius):
        response = scattering_ratios(radius, order) * radial
        upstream_total = np.exp(-1j * distance) - np.sum(
            (2 * order + 1) * (-1j) ** order * response
        )
        # Integrate the free plane exp(i*r*mu) by its exact Legendre moments.
        receiver_pairing = 4 * np.pi * np.sum(
            1j**order * (regular - response) * np.conj(residual)
        )
        return upstream_total * receiver_pairing

    derivative = -2 * (pairing(left) - pairing(right)).real
    return energy, distance * derivative / energy


def boundary_block(target_z, target_radius, mu, source_z, source_radius, order):
    """Outgoing axisymmetric basis normalized to P_l on its own sphere."""
    if target_z == source_z:
        return legvander(mu, order[-1])
    axial = (target_z - source_z) + target_radius * mu
    transverse = target_radius * np.sqrt((1 - mu) * (1 + mu))
    rho = np.hypot(axial, transverse)
    angular = legvander(axial / rho, order[-1])
    return angular * hankel(order, rho[:, None]) / hankel(order, source_radius)


def wall_system(centers, radii, orders, node_sets):
    rows = []
    prescribed = []
    for center, radius, mu in zip(centers, radii, node_sets):
        rows.append(
            np.hstack(
                [
                    boundary_block(center, radius, mu, other, size, order)
                    for other, size, order in zip(centers, radii, orders)
                ]
            )
        )
        prescribed.append(-np.exp(1j * (center + radius * mu)))
    return np.vstack(rows), np.concatenate(prescribed)


def two_sphere_modes(primary_radius, satellite_radius, distance, cutoffs):
    centers = (0.0, -distance)
    radii = (primary_radius, satellite_radius)
    orders = tuple(np.arange(degree + 1) for degree in cutoffs)
    samples = [roots_legendre(len(order))[0] for order in orders]
    matrix, prescribed = wall_system(centers, radii, orders, samples)
    solution = np.linalg.solve(matrix, prescribed)

    # Include both axial poles. These test angles are independent of collocation.
    check = np.cos(np.linspace(0, np.pi, 181))
    check_matrix, check_data = wall_system(centers, radii, orders, (check, check))
    error = np.max(np.abs(check_matrix @ solution - check_data))
    blocks = np.split(solution, [cutoffs[0] + 1])
    far_modes = tuple(
        block * (-1j) ** (order + 1) / hankel(order, radius)
        for block, order, radius in zip(blocks, orders, radii)
    )
    return far_modes, error


def finite_radius_ratio(distance, satellite_radius, cutoffs, quadrature_order):
    left, right = PRIMARY_RADII
    modes_l, error_l = two_sphere_modes(left, satellite_radius, distance, cutoffs)
    modes_r, error_r = two_sphere_modes(right, satellite_radius, distance, cutoffs)
    mu, weight = roots_legendre(quadrature_order)
    primary_basis = legvander(mu, cutoffs[0])
    satellite_basis = legvander(mu, cutoffs[1])
    primary_orders = np.arange(cutoffs[0] + 1)
    reference = primary_basis @ (
        reference_far_coefficients(left, primary_orders)
        - reference_far_coefficients(right, primary_orders)
    )
    perturbed = primary_basis @ (modes_l[0] - modes_r[0]) + np.exp(
        1j * distance * mu
    ) * (satellite_basis @ (modes_l[1] - modes_r[1]))
    change = perturbed - reference
    energy = 2 * np.pi * np.dot(weight, np.abs(reference) ** 2)
    energy_change = 2 * np.pi * np.dot(
        weight, 2 * (np.conj(reference) * change).real + np.abs(change) ** 2
    )
    ratio = distance * energy_change / (satellite_radius * energy)
    return ratio, max(error_l, error_r)


def main():
    print("k=1; primary radii 0.7, 1.3; satellite center (0,0,-r)")
    energy, _ = first_variation(DISTANCES[0], 24)
    print(f"Reference squared L2(S²) difference = {energy:.12f}")
    print("All ratios = r times the derivative (or forward difference) / reference energy.")
    print("    r       derivative        a=.020        a=.005        a=.001       a→0 fit")

    max_wall_error = 0.0
    max_degree_change = 0.0
    max_quadrature_change = 0.0
    max_derivative_change = 0.0
    max_fit_error = 0.0
    for distance in DISTANCES:
        _, derivative = first_variation(distance, 24)
        _, shorter_derivative = first_variation(distance, 14)
        max_derivative_change = max(max_derivative_change, abs(derivative - shorter_derivative))
        quadrature_order = max(96, int(1.5 * distance + 60))
        ratios = []
        for radius in SATELLITE_RADII:
            ratio, wall_error = finite_radius_ratio(distance, radius, (16, 6), quadrature_order)
            ratios.append(ratio)
            max_wall_error = max(max_wall_error, wall_error)

        radius = SATELLITE_RADII[-1]
        smaller_basis, _ = finite_radius_ratio(distance, radius, (12, 4), quadrature_order)
        finer_quad, _ = finite_radius_ratio(distance, radius, (16, 6), quadrature_order + 80)
        max_degree_change = max(max_degree_change, abs(ratios[-1] - smaller_basis))
        max_quadrature_change = max(max_quadrature_change, abs(ratios[-1] - finer_quad))
        # Linear extrapolation in a of the two tightest positive-radius secant slopes.
        large, small = SATELLITE_RADII[-2:]
        fit = (large * ratios[-1] - small * ratios[-2]) / (large - small)
        max_fit_error = max(max_fit_error, abs(fit - derivative))
        entries = "".join(f" {value:13.9f}" for value in (*ratios, fit))
        print(f"{distance:5.0f} {derivative:16.9f}{entries}")

    print(f"Max derivative change, degree 14 to 24             {max_derivative_change:.2e}")
    print(f"Max checked two-wall Dirichlet residual           {max_wall_error:.2e}")
    print(f"Max a=.001 ratio change, degrees (12,4) to (16,6) {max_degree_change:.2e}")
    print(f"Max a=.001 ratio change, +80 quadrature nodes     {max_quadrature_change:.2e}")
    print(f"Max extrapolation error versus exact derivative   {max_fit_error:.2e}")

    print("Large-distance ratios from the one-sphere series alone:")
    for distance in (1e4, 1e5, 1e6):
        _, ratio = first_variation(distance, 24)
        print(f"r={distance:9.0f}   {ratio:.10f}")
        if abs(ratio + 2) > 4 / distance:
            raise RuntimeError("The large-distance ratio differs from -2 beyond tolerance.")

    if max_wall_error > 1e-10 or max_derivative_change > 1e-10:
        raise RuntimeError("Boundary residual or one-sphere truncation exceeded tolerance.")
    if max_degree_change > 2e-7 or max_quadrature_change > 2e-7 or max_fit_error > 5e-5:
        raise RuntimeError("Independent finite-radius comparison exceeded tolerance.")


if __name__ == "__main__":
    main()
