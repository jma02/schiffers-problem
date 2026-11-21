"""Exact rational check of the massless-terminal model in hard-mixed-polarization.md."""

from fractions import Fraction


def solve_symmetric_2x2(a, off, c, first, second):
    determinant = a * c - off**2
    return ((c * first - off * second) / determinant,
            (a * second - off * first) / determinant)


def check(t, b=Fraction(1), r=Fraction(3)):
    frequency_squared = 2 * t
    epsilon = (t + t**2 / (2 * b - t)) / 2
    for odd in (0, 1):
        # One terminal has imposed value one. Opposite terminal is (-1)**odd.
        a = r + t + 2 * b * odd
        c = t + 2 * epsilon * odd
        off = -t
        h = solve_symmetric_2x2(a, off, c, r, Fraction(0))
        u = solve_symmetric_2x2(a - frequency_squared, off,
                                c - frequency_squared, r, Fraction(0))
        assert r * (1 - u[0]) == 0
        physical_mass_pairing = 2 * (h[0] * u[0] + h[1] * u[1])
        harmonic_energy = (2 * r * (1 - h[0])**2 + 2 * t * (h[0] - h[1])**2
                           + odd * (4 * b * h[0]**2 + 4 * epsilon * h[1]**2))
        assert harmonic_energy == frequency_squared * physical_mass_pairing
        determinant_at_frequency = (a - frequency_squared) * (c - frequency_squared) - off**2
        assert (determinant_at_frequency > 0) == bool(odd)
        if odd:
            assert u[1] == (2 * b - t) / t
    return frequency_squared


if __name__ == "__main__":
    for denominator in (8, 64, 512, 4096):
        value = check(Fraction(1, denominator))
        print(f"k squared = {value}: both terminal fluxes and energy residuals equal zero")
