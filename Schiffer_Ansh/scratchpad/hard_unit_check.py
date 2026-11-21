"""Exact endpoint arithmetic for the unit-wavenumber Neumann ball proof."""

from fractions import Fraction as F


def main():
    # Square the two positive bounds containing square roots.
    assert F(1, 18) < F("0.23571") ** 2
    dipole_poly = 1 - F(3, 10) + F(1, 56)
    assert dipole_poly**2 * F(2, 5) < F("0.45402") ** 2
    assert F(4, 15) * (1 - F(1, 7) + F(1, 168)) < F("0.23016")
    assert F(7, 90) < F("0.07778")
    exterior = sum(map(F, ("0.23571", "0.45402", "0.23016", "0.07778")))
    assert exterior < F("0.998")
    ratio = F(5, 2) * 45 / (F(19, 2) ** 2 * (1 + F(2, 135) ** 2))
    assert ratio > F("1.24")
    print(f"Exterior upper bound: {exterior} = {float(exterior):.6f}")
    print(f"Equatorial lower bound: {ratio} = {float(ratio):.6f}")


if __name__ == "__main__":
    main()
