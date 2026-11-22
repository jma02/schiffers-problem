"""Exact rational lower bound on the single-column separation of two 3D shape cells."""

from fractions import Fraction as Q


def check_ball_cells():
    dimension = 3
    k = Q(1)
    outer_radius = Q(1, 4)
    map_error = Q(1, 250)
    low_radius, high_radius = Q(1, 16), Q(1, 8)
    change = max(
        1 - (1 - map_error) ** dimension / (1 + map_error) ** 2,
        (1 + map_error) ** dimension / (1 - map_error) ** 2 - 1,
        1 - (1 - map_error) ** dimension,
        (1 + map_error) ** dimension - 1,
    )
    scale = k * outer_radius
    mass_penalty = Q(2, 3) * scale**2
    inverse_bound = (1 + mass_penalty) / (1 - scale - mass_penalty)
    assert inverse_bound == Q(25, 17)
    assert inverse_bound * change < 1
    root_upper = Q(1030777, 1000000)
    assert root_upper**2 > 1 + scale**2
    one_cell_error = (
        outer_radius * inverse_bound * (2 * scale + root_upper)
        * inverse_bound * change / (1 - inverse_bound * change)
    )
    gap = high_radius - low_radius
    # sin x >= x-x^3/6 on this positive interval.
    mean_lower = gap - gap**3 / 6 - 2 * one_cell_error
    assert mean_lower > Q(28, 1000)
    # pi > 3.14.
    assert 4 * Q(314, 100) * mean_lower**2 > Q(99, 1000) ** 2
    print(f"tensor error <= {float(change):.11f}")
    print(f"one-cell spherical-mean error <= {float(one_cell_error):.11f}")
    print(f"electrical spherical-mean separation >= {float(mean_lower):.11f}")


def check_one_percent_and_larger_cells():
    x = Q(1, 4)
    inverse = (1 + 2 * x**2 / 3) / (1 - 7 * x**2 / 6)
    assert inverse == Q(100, 89)
    # exp(u) <= 1/(1-u), with u=x²/4=1/64.
    load = Q(1062, 1000)
    assert load**2 > 1 + 2 * x**2 / (1 - x**2 / 4)
    gap = Q(1, 16)
    for s, target in ((Q(1, 100), Q(41, 1000)), (Q(1, 40), Q(5, 1000))):
        tensor = (3 * s + s**2) / (1 - s)
        error = x * inverse * load * inverse * tensor / (1 - inverse * tensor)
        separation = gap - gap**3 / 6 - 2 * error
        assert separation > target
        print(f"at deformation {float(s):.3f}, mean separation >= {float(separation):.11f}")


if __name__ == "__main__":
    check_ball_cells()
    check_one_percent_and_larger_cells()
