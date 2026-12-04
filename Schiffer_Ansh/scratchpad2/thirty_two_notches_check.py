"""Exact margins for the rational radial obstacle at frequencies 7.99 to 8.01."""

from fractions import Fraction as Q


def verify():
    count = 32
    epsilon = Q(1, 10**24)
    neighborhood = Q(1, 10**18)
    core = Q(4, 100)
    outer_radius = 1 + neighborhood
    notch_half_angle = Q(1, 10**16)
    max_one_minus_cos = (count * notch_half_angle) ** 2 / 2
    wall_radius_at_notch = Q(1, count) + max_one_minus_cos * (
        Q(1, 2) + Q(10, 3) / epsilon
    )
    assert wall_radius_at_notch < Q("0.032")
    assert core - neighborhood > Q("0.039")
    assert 2 * neighborhood / Q("0.039") < notch_half_angle

    angular_step = Q(1, 10**7)
    lower_one_minus_cos = 2 * (count * angular_step) ** 2 / Q(22, 7) ** 2
    radial_deficit = epsilon / (Q(2, 3) * lower_one_minus_cos)
    assert radial_deficit < Q(1, 10**11)
    assert angular_step + radial_deficit + neighborhood < Q(25, 10**8)
    assert 3 * epsilon < (Q(2, 10**12)) ** 2

    mass_to_energy = 2 * core**2 + 12 * outer_radius**2 / count**2
    assert mass_to_energy * Q("8.01") ** 2 < 1
    print(f"Upper radius on notch arcs: {float(wall_radius_at_notch):.10f}")
    print(f"Upper radial deficit on displaced rays: {float(radial_deficit):.5g}")
    print(f"Interior first eigenvalue exceeds {float(1 / mass_to_energy):.8f}.")

    steep_epsilon = Q(1, 10**12)
    steep_neighborhood = Q(6, 10**10)
    arc = Q(17, 10**9)
    assert Q("1.1") * steep_neighborhood / core < arc
    z_upper = (count * arc) ** 2 / 2
    assert Q(1, count) + z_upper / 2 + (z_upper * Q(10, 3) / steep_epsilon) ** 12 < Q("0.032")
    step = Q(2, 10**7)
    z_lower = 2 * (count * step) ** 2 / Q(22, 7) ** 2
    assert z_lower * Q(2, 3) / steep_epsilon > Q("5.5")
    assert 1 / Q("5.5") ** 12 < Q(2, 10**9)
    assert step + Q(2, 10**9) + steep_neighborhood < Q(25, 10**8)
    assert count * step / Q("3.14") + Q(4, 10**9) < Q(21, 10**7)
    assert (2 * core**2 + 12 * (1 + steep_neighborhood) ** 2 / count**2) * Q("8.01") ** 2 < 1
    print("Steep-profile neighborhood 6e-10 and lost-area fraction <2.1e-6 passed.")


if __name__ == "__main__":
    verify()
