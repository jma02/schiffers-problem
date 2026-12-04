"""Certify a native disk frequency where the real pressure pencil is singular."""

from flint import acb, arb, ctx


def discriminator(k):
    cutoff = 50
    hankel = [acb(k.bessel_j(n), k.bessel_y(n)) for n in range(cutoff + 1)]
    c = [acb(0, 1)**n / h for n, h in enumerate(hankel)]
    p = sum((a * b.conjugate()).real for a, b in zip(c, c[1:]))
    z = sum(a * b for a, b in zip(c, c[1:]))
    gain = 2 * cutoff / k - 1
    assert hankel[-1].imag < hankel[-2].imag < 0 and gain > 1
    tail = 1 / (abs(hankel[-1].imag)**2 * gain * (1 - 1 / gain**2))
    enclosure = arb(0, tail)
    p += enclosure
    z += acb(enclosure, enclosure)
    return p*p - abs(z)**2


if __name__ == "__main__":
    ctx.prec = 256
    lo = discriminator(arb(1) / 2)
    hi = discriminator(arb(1))
    assert lo < 0 < hi
    print(f"k=1/2  {lo.str(12)}")
    print(f"k=1    {hi.str(12)}")
