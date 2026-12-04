"""Check the rational margins in the three-dimensional positive receiver."""

from fractions import Fraction


def isolated_error(electrical_radius):
    x = electrical_radius
    return x * (6 + (1 + 3 * x) / (1 - 3 * x))


def three_reading_margins(electrical_radius):
    x = electrical_radius
    error = isolated_error(x)
    lift = (Fraction(1, 3) + x) / (1 - 3*x)
    slope = (1 + error) * Fraction(3, 2) * (3 + lift) * x
    short = Fraction(5, 9) * (1 - error)**2 - 2*slope
    long = (1 - error)**2 / 7 - (2 + Fraction(5, 6)*Fraction(22, 7))*slope
    return min(short, long), (1 + error)**2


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
    assert Fraction(1, 4) + (Fraction(7, 4) + Fraction(1, 2))**2 < Fraction(49, 9)
    margin, _ = three_reading_margins(Fraction(1, 400))
    assert margin > Fraction(1, 16)
    sharper, amplitude = three_reading_margins(Fraction(1, 1000))
    assert sharper > amplitude/10
    assert Fraction(86, 100)/7 - (2 + Fraction(5, 6)*Fraction(22, 7))*Fraction(115, 10000) > Fraction(1, 16)
    print(f"Lower sector coefficient {float(sector):.8f} > 1/2.")
    print(f"Two-lobe interaction {float(interaction):.8f}, phase error {float(coupled_error):.8f}.")
    print(f"Blind-placement receiver gap at least {gap_per_radius} times the outer radius.")
    print(f"Three fixed receiver factors exceed {float(margin):.8f} and {float(sharper):.8f}.")


if __name__ == "__main__":
    main()
