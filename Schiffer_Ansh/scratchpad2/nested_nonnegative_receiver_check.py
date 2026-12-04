"""Check the rational margins in the three-dimensional positive receiver."""

from fractions import Fraction


def isolated_error(electrical_radius):
    x = electrical_radius
    return x * (6 + (1 + 3 * x) / (1 - 3 * x))


def main():
    upper = Fraction(71, 1000)
    assert isolated_error(Fraction(1, 100)) < upper
    # cos(pi/4 + 2 asin(e)) >= 0.7 (1-2e^2-2e).
    sector = (1 - upper) ** 2 * Fraction(7, 10) * (1 - 2 * upper**2 - 2 * upper)
    assert sector > Fraction(1, 2)

    x = Fraction(1, 200)
    separation = 50
    interaction = (2 * x) / ((1 - 3 * x) * (separation - 3 * x))
    local_lift = (Fraction(1, 3) + x) / (1 - 3 * x)
    coupled_error = isolated_error(x) + Fraction(3, 2) * (1 + local_lift) * interaction / (1 - interaction)
    assert interaction < Fraction(204, 10**6)
    assert coupled_error < Fraction(36, 1000)

    gap_per_radius = Fraction(19, 20) * Fraction(1, 3) * Fraction(1, 2) * Fraction(1, 12)
    assert gap_per_radius == Fraction(19, 1440)
    upper_magnitude = 1 + 107 * Fraction(1, 100)**2
    pedestal = Fraction(1, 100)
    assert (Fraction(1, 24) - pedestal*upper_magnitude) / (1 + pedestal) > Fraction(1, 33)
    assert 24 * upper_magnitude**2 < 25
    assert 12 * upper_magnitude**2 < 13
    print(f"Lower sector coefficient {float(sector):.8f} > 1/2.")
    print(f"Two-lobe interaction {float(interaction):.8f}, phase error {float(coupled_error):.8f}.")
    print(f"Blind-placement receiver gap at least {gap_per_radius} times the outer radius.")


if __name__ == "__main__":
    main()
