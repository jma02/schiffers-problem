"""Certify the local unknown-center test for an order-16 class at kR=10."""

from flint import acb, arb, ctx


def main():
    ctx.prec = 256
    cutoff = 64
    k = arb(10)
    h = [acb(k.bessel_j(n), k.bessel_y(n)) for n in range(cutoff + 1)]
    c = [4 * acb(0, 1) * v.real / v for v in h]
    gain = 2 * cutoff / k - 1
    assert h[-1].imag < h[-2].imag < 0 and gain > 1
    edge = 4 / abs(h[-1].imag)
    angular_tail = 2 * edge / (gain - 1)
    product_tail = edge**2 / (gain * (1 - 1 / gain**2))
    error = arb(0, angular_tail)

    def f(theta):
        midpoint = c[0] + 2 * sum(c[n] * (n*theta).cos()
                                  for n in range(1, cutoff + 1))
        return midpoint + acb(error, error)

    pi = arb.pi()
    sample = abs(f(9*pi/8))
    products = sum((-1)**n * (c[n] * c[n+1].conjugate()).imag
                   for n in range(cutoff))
    slope = f(pi).real + (products + arb(0, product_tail)) / 2
    assert sample > 0 and not slope.contains(0)
    print(f"Reciprocal sample magnitude     {sample.str(12)}")
    print(f"Half-turn residual slope / 2k   {slope.str(12)}")


if __name__ == "__main__":
    main()
