"""Certify the protected-circular-flux example against an independent Wronskian."""

from flint import acb, arb, ctx


def main():
    ctx.prec = 180
    k, n, radius = arb(6), 7, arb(1)/8
    def hankel(order, z):
        return acb(z.bessel_j(order), z.bessel_y(order))

    radial_coefficient = -(acb(0, 1)**n) * k.bessel_j(n) / hankel(n, k)
    z = k * radius
    reg = z.bessel_j(n)
    reg_prime = (z.bessel_j(n-1)-z.bessel_j(n+1))/2
    out = hankel(n, z)
    out_prime = (hankel(n-1, z)-hankel(n+1, z))/2
    # The regular incident contribution has identically zero Wronskian.
    integral = 2*arb.pi()*radius*k*radial_coefficient*(out_prime*reg - out*reg_prime)
    exact = acb(0, 4)*radial_coefficient
    assert integral.overlaps(exact)
    assert abs(integral) > arb("0.1")
    assert arb(7)/8*(arb(1)/20).exp() < 1
    assert 128 + (16*arb.pi()).ceil() < 192
    assert arb(1)/8 + 4*arb(1)/128 < arb(1)/4
    print("Integrated disk flux modulus", abs(integral).str(16))
    print("Strip and 192-step source-contour bounds checked.")


if __name__ == "__main__":
    main()
