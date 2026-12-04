"""Arb check of the angular Gram form, radial omissions, and Sturm margin."""

from functools import lru_cache

from flint import arb, ctx

from angular_gap_spectrum_check import radial_wall_value
from radial_transfer_check import angular_disk_counts


def main():
    ctx.prec = 160
    upper, effective = arb("7.545"), arb("7.536")
    excess = arb("1.59")**2-1
    assert angular_disk_counts("7.545") == [2,2,1,1,0]

    @lru_cache(maxsize=None)
    def kernel(lower, upper):
        angle = arb(lower).union(arb(upper))*arb.pi()/1800
        gram = (arb(1)/4+arb(2)/3*angle.cos()+arb(19)/24*(2*angle).cos()
                -(arb.pi()-angle)*(2*angle).sin()/2)
        return 2*angle.cos()-excess*gram

    diag = kernel(0,0)
    boxes = 0
    for first in range(1150,1250):
        h12 = kernel(first,first+1)
        for second in range(1150,1250):
            third_lo = max(1150,3600-first-second-2)
            third_hi = min(1250,3600-first-second)
            if third_lo > third_hi:
                continue
            h23 = kernel(second,second+1)
            h13 = kernel(third_lo,third_hi)
            a, b = 2*(diag-h13), 2*(diag-h23)
            off = diag+h12-h13-h23
            assert a > 0 and a*b-off**2 > 0
            boxes += 1

    for n, belt in [(1,"1.59"),(2,"1"),(4,"2")]:
        value = radial_wall_value(upper,n,arb(belt),arb("0.10"),arb("0.33"))
        assert (value < 0 if n in (1,2) else value > 0)
        print(f"Order {n} at the rim:",value.str(12))
    assert (1+excess*arb("0.00015")/arb("0.10"))*effective**2 < upper**2
    print(f"Angular Gram form positive on all {boxes} feasible angle boxes.")
    print("Omitted radial length 0.00015 fits the 7.545 frequency margin.")


if __name__ == "__main__":
    main()
