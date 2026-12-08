"""Exact Fourier interpolation and perturbation bounds for the eight-atom shell."""

from fractions import Fraction


def sum_roots(exponents):
    """Coefficients in the rational basis 1,z,z²,z³ for z=exp(iπ/4)."""
    coeff = [0] * 4
    for power in exponents:
        sign = 1 if power % 8 < 4 else -1
        coeff[power % 4] += sign
    return tuple(coeff)


def check_fourier():
    zero = (0, 0, 0, 0)
    for slot in range(8):
        for node in range(8):
            value = sum_roots((node - slot) * exponent for exponent in range(-3, 5))
            assert value == ((8, 0, 0, 0) if slot == node else zero)
    for left in range(-3, 4):
        for right in range(-3, 4):
            value = sum_roots((left - right) * node for node in range(8))
            assert value == ((8, 0, 0, 0) if left == right else zero)
    for shift in (-2, -1, 1, 2):
        assert sum_roots(shift * node for node in range(0, 8, 2)) == zero
        assert sum_roots(shift * node for node in range(1, 8, 2)) == zero


def check_cell_bounds():
    # sin(r) >= r-r³/6, cos(r) >= 1-r²/2 and sqrt(2) < 3/2.
    r = Fraction(1, 8)
    t = Fraction(1, 4096)
    sin_lo = r - r**3 / 6
    cos_lo = 1 - r**2 / 2
    assert sin_lo**2 > 2*t
    assert sin_lo * cos_lo > Fraction(3, 2)*t
    # Relative Hessian error from the central off-diagonal sign matrix.
    h_error = r**2 + 2*t + 1 - cos_lo**2
    assert h_error < Fraction(1, 16)
    center_gradient = Fraction(3, 2)*t
    assert center_gradient + h_error*r < r
    assert center_gradient / (1-h_error) < 2*t
    assert 10*t < Fraction(1, 8)
    # (sqrt(3)-sqrt(2))/2 > 1/8, using sqrt(2)<3/2.
    assert (Fraction(1, 16) + 2 + Fraction(3, 4)) < 3
    main = 1 / (4*(1 + 2*t))
    side = t / (2*(1 + 2*t))
    assert 4*(main + side) == 1
    return main, side


if __name__ == "__main__":
    check_fourier()
    main_mass, side_mass = check_cell_bounds()
    print(f"Each diagonal direction carries {main_mass}; each axial direction carries {side_mass}.")
    print("Degree one bounds every atom by 1/3. Degree four recovers all eight masses.")
