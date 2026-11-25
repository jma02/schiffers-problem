"""Check a dimensionless 3D parallel guard aperture by Arb Bessel bounds."""

from flint import arb, ctx


def main():
    ctx.prec = 100
    scaled_radius = arb("1.61")
    area = arb.pi() * scaled_radius**2
    interior = scaled_radius.bessel_j(1) / scaled_radius.bessel_j(0)
    exterior = scaled_radius.bessel_k(1) / scaled_radius.bessel_k(0)
    margin = exterior - interior
    assert 1 - scaled_radius**2 / 4 > 0
    assert area > arb("8.14332")
    assert margin > arb(".0092")
    print("Certified dimensionless area", area)
    print("Normalized strictly positive conormal jump", margin)


if __name__ == "__main__":
    main()
