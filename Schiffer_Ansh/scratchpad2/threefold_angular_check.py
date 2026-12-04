"""A rotating equilateral zero triple at every radius, with interval Sturm signs."""

from fractions import Fraction

from flint import arb, ctx

from angular_gap_spectrum_check import radial_wall_value
from radial_transfer_check import angular_disk_counts


def main():
    ctx.prec = 160
    cutoff = 600
    cauchy_bound = Fraction(1,3)
    cauchy_bound += sum(Fraction(1,n*n-4) for n in range(4,cutoff+1) if n%3)
    # For n>cutoff, 1/(n²-4)<1/(n-1)² and integral comparison finishes.
    cauchy_bound += Fraction(1,cutoff-1)
    assert (Fraction(33,20)**2-1)*cauchy_bound < 1
    k = arb("7.536")
    assert angular_disk_counts("7.536") == [2,2,1,1,0]
    wall = {}
    for n, order in [(1,"1.65"), (2,"1"), (4,"2")]:
        wall[n] = radial_wall_value(k,n,arb(order),arb("0.10"),arb("0.31"))
    assert wall[1] < 0 and wall[2] < 0 and wall[4] > 0
    print("Upper bound for inverse-weight sum:", float(cauchy_bound))
    for n, value in wall.items():
        print(f"Order {n} at the rim:", value.str(12))


if __name__ == "__main__":
    main()
