"""Certified Bessel signs for the nonsymmetric k=129/20 winding example.

Requires python-flint (Arb). The only noninteger input to Bessel functions is
the exact rational k=129/20, built by division in ball arithmetic.
"""

from flint import acb, arb, ctx


def main(wavenumber=None):
    ctx.prec = 160
    k = arb(129) / 20 if wavenumber is None else wavenumber
    pi = arb.pi()
    cutoff = 30
    j = [k.bessel_j(n) for n in range(cutoff + 1)]
    y = [k.bessel_y(n) for n in range(cutoff + 1)]
    # Y_{n+1}=(2n/k)Y_n-Y_{n-1} gives |Y_{n+1}|>8|Y_n| for n>=30.
    assert y[cutoff] < y[cutoff - 1] < 0 and 2 * cutoff / k - 1 > 8
    tail = 2 / abs(y[cutoff]) * 8 / 7
    assert tail < arb("1e-14")
    assert abs(acb(j[1], y[1])) < 2 * abs(acb(j[0], y[0]))
    phase = acb(0, 47*pi/90).exp()
    powers = [acb(1), acb(0, 1), acb(-1), acb(0, -1)]
    coefficients = [(1 if n == 0 else 2) * powers[n % 4] / acb(j[n], y[n])
                    for n in range(cutoff)]
    for index, angle in enumerate([0, 27, 55, 84, 113, 146, 189, 240]):
        theta = angle * pi / 240
        sample = (phase * sum(c * (n * theta).cos()
                              for n, c in enumerate(coefficients))).real
        signed = (-1 if index % 2 == 0 else 1) * sample - tail
        assert signed > arb("0.13")
        print(f"theta={angle}*pi/240, projected disk sum {sample.str(9)}")
    # Eight trial modes below k: two radial order-zero eigenvalues and first
    # eigenvalues of orders 1,2,3, each of the latter having multiplicity two.
    assert arb(3).bessel_j(0) < 0 and arb(4).bessel_j(0) < 0 and arb(6).bessel_j(0) > 0
    assert arb(4).bessel_j(1) < 0 and arb(6).bessel_j(2) < 0 and j[3] < 0
    eps = arb("1e-10")
    assert 17 * pi**2 / (4 * (1 + 2*eps)**2) > k**2
    assert (arb(23)/10).bessel_j(0) > 0
    assert 8 * (arb(23)/10)**2 > k**2 * (1+2*eps)**2
    assert (2 / pi) * arb("0.13") - arb("0.03") - 13000 * eps > arb(".05")
    assert 500000 * eps < arb(".05") * arb(".00002").sqrt()
    assert 27 * 163 * 16 + 37 * 16 + 4 * 16 + 256 < 72000
    assert 2 * 12 / arb(3) > 144000 * eps
    print("14 alternating signs, 8 disk trials, square eigenvalue gap, "
          "and perturbation margins verified")


if __name__ == "__main__":
    main()
