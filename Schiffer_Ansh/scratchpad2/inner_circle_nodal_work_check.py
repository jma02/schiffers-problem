"""Exact-sign inner-circle nodal work test for k=64 and x=4."""

from fractions import Fraction
from flint import arb, ctx


def second_kind(z, count):
    values = [z.bessel_y(0), z.bessel_y(1)]
    for n in range(1, count - 1):
        values.append((2 * n / z) * values[-1] - values[-2])
    return values


def main():
    ctx.prec = 384
    k, x, center, cutoff = arb(64), arb(4), 512, 2048
    jk = [k.bessel_j(n) for n in range(cutoff)]
    yk = second_kind(k, cutoff)
    jx = [x.bessel_j(n) for n in range(cutoff + 1)]
    yx = second_kind(x, cutoff + 1)
    # Monotonicity of z J'_n between the zeros of J_n supplies the
    # eigenvalue count in the accompanying note.
    assert jx[1] < 0 and jx[1] - x * jx[2] < 0
    assert jx[2] > 0 and 2 * jx[2] - x * jx[3] < 0
    assert jx[3] > 0 and 3 * jx[3] - x * jx[4] > 0
    # Covers also k in [63,65] with x=4 for continuity of the sums.
    ratio = Fraction(4, 5)
    assert 3 * Fraction(65**2, 8 * cutoff) < ratio
    assert ratio * Fraction(cutoff + 1, cutoff) ** 2 < Fraction(9, 10)
    assert 10000 * (cutoff + 530) ** 2 * ratio**cutoff < 1
    coeffs = []
    residual_square = arb(2)  # tail sum < 1; m=0 has doubled Parseval weight
    second_bound = arb(1)
    for n in range(cutoff):
        # Real part of i^n (Y_n(k)+iJ_n(k))/(J_n(k)^2+Y_n(k)^2),
        # times [Y_n(k)J_n(x)-J_n(k)Y_n(x)].
        phase = (yk[n], -jk[n], -yk[n], jk[n])[n % 4]
        factor = (1 if n == 0 else 2) * phase / (jk[n] ** 2 + yk[n] ** 2)
        value = factor * (yk[n] * jx[n] - jk[n] * yx[n])
        radial = n * value - x * factor * (yk[n] * jx[n + 1] - jk[n] * yx[n + 1])
        coeffs.append(value)
        second_bound += n**2 * abs(value)
        residual_square += (2 if n == 0 else 1) * (radial + center * value) ** 2
    residual_square *= arb.pi()

    halfwidth = arb(7) / (10 * center)
    minimum_ratio = None
    for mark in range(-6, 8):
        theta = arb.pi() * (arb(1) / 2 + arb(mark) / center)
        sine_step, cosine_step = theta.sin(), theta.cos()
        cosine, sine = arb(1), arb(0)
        value, derivative = arb(0), arb(0)
        for n, coefficient in enumerate(coeffs):
            value += coefficient * cosine
            derivative -= n * coefficient * sine
            # Restart the trigonometric recurrence to control interval width.
            if (n + 1) % 32 == 0:
                angle = (n + 1) * theta
                cosine, sine = angle.cos(), angle.sin()
            else:
                cosine, sine = (cosine * cosine_step - sine * sine_step,
                                sine * cosine_step + cosine * sine_step)
        signed = (-1 if mark % 2 == 0 else 1) * value
        amplitude = (signed - 1 - halfwidth * (abs(derivative) + 1)
                     - halfwidth**2 * second_bound / 2)
        assert amplitude > 0, (mark, signed)
        ratio = center**2 * 2 * halfwidth * amplitude**2 / residual_square
        assert ratio > arb("2.62"), (mark, ratio)
        minimum_ratio = ratio if minimum_ratio is None else ratio.min(minimum_ratio)
    print(f"14 alternating marked intervals. Minimum work ratio {minimum_ratio}.")


if __name__ == "__main__":
    main()
