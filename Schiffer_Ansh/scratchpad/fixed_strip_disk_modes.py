"""Check the physical disk linearized mode pair at fixed ka using Arb."""

from math import factorial

from flint import acb, arb, ctx


def hankel_modulus(order, wave_radius):
    argument = acb(wave_radius)
    return abs(argument.bessel_j(order) + acb(0, 1) * argument.bessel_y(order))


def main():
    ctx.prec = 180
    wave_radius = arb(2)
    print("ka=2, balanced Hadamard amplitude divided by leading factorial term")
    print("n    ratio")
    for degree in (12, 24, 48, 96, 192, 384):
        first = degree // 2
        second = degree - first
        exact = 1 / (
            hankel_modulus(first, wave_radius)
            * hankel_modulus(second, wave_radius)
        )
        leading = (
            arb.pi() ** 2
            * first
            * second
            * (wave_radius / 2) ** degree
            / (factorial(first) * factorial(second))
        )
        ratio = exact / leading
        print(f"{degree:3d}  {ratio.str(12)}")


if __name__ == "__main__":
    main()
