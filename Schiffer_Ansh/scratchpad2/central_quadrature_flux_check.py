"""Certify an interior flux contradiction for every real disk quadrature."""

from fractions import Fraction

from flint import arb, ctx

from central_burial_flux_check import ball, summand
from radial_transfer_check import angular_disk_counts


def main():
    ctx.prec = 160
    guard = arb("0.505")
    upper = Fraction(7536,1000)
    assert angular_disk_counts("7.536") == [2,2,1,1,0]
    assert angular_disk_counts("3.53") == [1,0,0,0,0]
    assert angular_disk_counts("3.81") == [1,0,0,0,0]
    assert guard*7 > arb("3.53") and guard*ball(upper) < arb("3.81")
    start, step = Fraction(7), Fraction(1,1000)
    boxes = 0
    while start < upper:
        end = min(start+step, upper)
        k = ball(start).union(ball(end))
        x = guard*k
        weight8 = 2*summand(k,x,8)
        weight9 = 2*summand(k,x,9)
        mod8 = (k.bessel_j(8)**2+k.bessel_y(8)**2).sqrt()
        mod9 = (k.bessel_j(9)**2+k.bessel_y(9)**2).sqrt()
        dot = 2/(arb.pi()*k*mod8*mod9)
        assert weight8 > 0 and weight9 > 0 and dot < 1
        # Lower eigenvalue of a pair of unit vector outer products.
        lower = weight8.min(weight9)*(1-dot)
        for n in range(4):
            jx, yx = x.bessel_j(n), x.bessel_y(n)
            assert abs(jx) > 0
            lower -= (1 if n == 0 else 2)*(arb("0.5")+abs(yx/jx))
        assert lower > 10
        boxes += 1
        start = end
    print(f"Certified both high-mode directions on {boxes} frequency boxes.")
    print("Every unit real quadrature has continued-disk flux defect < -40.")


if __name__ == "__main__":
    main()
