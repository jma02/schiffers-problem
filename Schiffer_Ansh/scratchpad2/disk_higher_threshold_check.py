"""Count the most favorable pressure projection at each higher disk eigenfrequency."""

from fractions import Fraction
from math import floor

from flint import arb, ctx

from disk_frequency_atlas_check import (as_arb, certify_box, eigenvalue_count,
                                       monotone_phase_range)


def bracket(n, lo, hi):
    left = as_arb(lo).bessel_j(n)
    right = as_arb(hi).bessel_j(n)
    assert left*right < 0
    while hi-lo > Fraction(1, 10**17):
        mid = (lo+hi)/2
        val = as_arb(mid).bessel_j(n)
        assert val < 0 or val > 0
        if left*val > 0:
            lo, left = mid, val
        else:
            hi = mid
    return lo, hi


def main():
    ctx.prec = 128
    for left,right,needed in [("7.02","7.274",7), ("7.274","7.275",8)]:
        pending = [(Fraction(left),Fraction(right))]
        leaves = 0
        while pending:
            a,b = pending.pop()
            if certify_box(a,b,needed):
                leaves += 1
            else:
                assert b-a > Fraction(1,1000000)
                midpoint = (a+b)/2
                pending.extend([(a,midpoint),(midpoint,b)])
        print(f"[{left},{right}] certified {needed} changes in {leaves} frequency boxes")
    assert 9*(arb("2.4048")/arb("7.275"))**2 > arb(".9834")
    assert 8*(arb("2.4048")/arb("7.274"))**2 > arb(".87438")
    assert 8*(arb("2.405")/arb("7.02"))**2 < arb(".94")
    assert eigenvalue_count("2.4048") == 0
    assert arb("2.405").bessel_j(0) < 0
    assert eigenvalue_count(str(Fraction(".98")*Fraction("7.274"))) == 10
    assert eigenvalue_count("7.275") == 10
    left, right = Fraction("7.02"), Fraction(12)
    grid = [left] + [Fraction(q, 20) for q in range(141,241)]
    roots = []
    for n in range(13):
        previous = as_arb(left).bessel_j(n)
        for lo, hi in zip(grid[:-1],grid[1:]):
            val = as_arb(hi).bessel_j(n)
            if previous*val < 0:
                roots.append((*bracket(n,lo,hi),n))
            previous = val
    count = eigenvalue_count(str(left))
    for lo, hi, n in sorted(roots):
        assert eigenvalue_count(str(lo)) == count
        delta, _, _ = monotone_phase_range(str(lo),str(hi))
        turns = floor(float(delta))
        assert turns < delta < turns+1
        maximum = turns+1
        trials = maximum+2
        assert trials <= count
        assert (maximum+1)*arb("2.405")**2 < as_arb(lo)**2
        print(f"n={n} k~{float((lo+hi)/2):.8f}  "
              f"phase drop/pi {delta.str(9)}  max changes {maximum}  "
              f"trials {trials}  lower {count}")
        count += 1 if n == 0 else 2
    assert count == eigenvalue_count(str(right))


if __name__ == "__main__":
    main()
