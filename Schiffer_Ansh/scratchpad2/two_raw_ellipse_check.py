"""Two signs from two physical receivers on a noncircular soft ellipse."""

from flint import acb, arb, ctx


def main():
    ctx.prec = 160
    k = arb(1) / 2
    even = acb(0)
    odd = acb(0)
    cutoff = 14
    yn = [k.bessel_y(n) for n in range(cutoff + 1)]
    assert yn[-1] < yn[-2] < 0 and (2 * cutoff / k - 1) > 8
    hankel0 = acb(k.bessel_j(0), yn[0])
    hankel1 = acb(k.bessel_j(1), yn[1])
    assert abs(hankel1) < 2 * abs(hankel0)
    for n in range(cutoff):
        jn = k.bessel_j(n)
        mode = (1 if n == 0 else 2) * jn / acb(jn, yn[n])
        if n % 2:
            odd += mode
        else:
            even += mode
    # |J_n(k)|<=1 and |Y_{n+1}(k)|>=8|Y_n(k)| in the omitted tail.
    tail = (2 * arb(8) / 7) / abs(yn[-1])
    assert tail < arb("1e-16")
    box = acb(arb(0, tail), arb(0, tail))
    cosine = -4 * acb(0, 1) * (even + box)
    sine = 4 * (odd + box)
    phase = acb(2, -1) / arb(5).sqrt()
    shift = arb.pi() / 6
    plus = (phase * (shift.cos() * cosine + shift.sin() * sine)).real
    minus = (phase * (shift.cos() * cosine - shift.sin() * sine)).real
    assert plus > arb(".34") and minus < -arb(".40")
    delta = arb(1) / 10000
    correction = 882 * delta
    assert plus - correction > arb(".25") and minus + correction < -arb(".31")
    assert k * (1 + delta) + shift < arb.pi() / 2
    print("Projected disk pairings", plus.str(12), minus.str(12))
    print("Certified ellipse pairings exceed +0.25 and fall below -0.31.")


if __name__ == "__main__":
    main()
