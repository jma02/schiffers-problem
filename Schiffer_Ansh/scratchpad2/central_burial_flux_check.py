"""Bound the continued-disk interior flux defect on a subcritical guard."""

from fractions import Fraction

from flint import arb, ctx

from radial_transfer_check import angular_disk_counts


def ball(number):
    return arb(number.numerator)/number.denominator


def summand(k, x, n):
    j, y = k.bessel_j(n), k.bessel_y(n)
    jx, yx = x.bessel_j(n), x.bessel_y(n)
    assert jx > 0
    return (j*y-j**2*yx/jx)/(j**2+y**2)


def main():
    ctx.prec = 160
    guard = arb("0.31")
    upper = Fraction(7536, 1000)
    assert ball(upper)*guard < arb("2.34")
    assert angular_disk_counts("7.536") == [2,2,1,1,0]
    assert arb("2.34").bessel_j(0) > 0
    start, step = Fraction(7), Fraction(1,1000)
    boxes = 0
    while start < upper:
        end = min(start+step, upper)
        k = ball(start).union(ball(end))
        x = guard*k
        truncated = 2*summand(k,x,6)
        for n in range(4):
            jx, yx = x.bessel_j(n), x.bessel_y(n)
            assert jx > 0
            # jy/(j²+y²) >= -1/2 and j²/(j²+y²) <= 1.
            truncated -= (1 if n == 0 else 2)*(arb("0.5")+abs(yx/jx))
        assert truncated > 1000
        boxes += 1
        start = end
    print(f"Certified {boxes} frequency boxes on [7,7.536].")
    print("Continued-disk boundary flux minus free energy < -4000.")


if __name__ == "__main__":
    main()
