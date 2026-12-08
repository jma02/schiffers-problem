"""Rational bounds for three marked phase saddles of an entire Helmholtz field."""

from fractions import Fraction as F


def main():
    epsilon = F(1, 10**13)
    side = F(1, 16)
    near = F(7, 32)
    far = F(9, 32)
    small = F(1, 32)

    # Alternating Taylor bounds for sin and cos on the marked squares.
    assert near - near**3 / 6 > F(1, 5)
    assert (1 - small**2 / 2) ** 2 > F(98, 100)
    sign_margin = (1 - small**2 / 2) - (1 - near**2 / 2 + near**4 / 24)
    assert sign_margin > 2 * epsilon
    assert far**2 + small**2 < F(1, 4)

    variance = F(1, 25) * side**2 / 12
    gram_floor = side**2 * variance * F(98, 100) / 2 - 4 * epsilon * side**2
    assert gram_floor > F(2, 10**8)

    # |grad beta| <= 4 epsilon, |U| <= 2, |J| <= 4, disk area = pi.
    energy = F(22, 7) * (64 * epsilon**2 + 16 * epsilon)
    assert energy < 100 * epsilon
    coarse_error = 8 * 100 * epsilon / F(2, 10**8)
    radius_gap = F(5021, 5000) ** 2 - 1
    assert coarse_error == F(1, 250) < F(41, 10000) < radius_gap
    print(f"Minimum marked-patch Gram eigenvalue exceeds {float(gram_floor):.9g}.")
    print(f"Rayleigh error is below {float(coarse_error)}; polygon gap exceeds {float(radius_gap)}.")


if __name__ == "__main__":
    main()
