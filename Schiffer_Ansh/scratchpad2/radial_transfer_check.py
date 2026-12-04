"""Radial chamber splitting, a four-mode obstruction, and fixed-band pressure."""

from fractions import Fraction

from flint import arb, ctx

from atlas_endpoint_check import root_box
from disk_frequency_atlas_check import certify_box, disk_data, eigenvalue_count


def det_at_radius(inner_argument, frequency, order):
    return (inner_argument.bessel_j(order)*frequency.bessel_y(order)
            -inner_argument.bessel_y(order)*frequency.bessel_j(order))


def angular_disk_counts(frequency):
    h, _ = disk_data(frequency)
    counts = [0]*10
    for n in reversed(range(9)):
        assert h[n].real > 0 or h[n].real < 0
        assert h[n+1].real > 0 or h[n+1].real < 0
        counts[n] = counts[n+1]+int((h[n].real > 0)!=(h[n+1].real > 0))
    return counts[:5]


def main():
    ctx.prec = 160
    j11 = root_box("3.8317059","3.8317060",1)
    j01 = root_box("2.4048255","2.4048256",0)
    t = root_box("7.0155866","7.0155867",1)
    upper = arb("7.536")
    assert angular_disk_counts("7.536") == [2,2,1,1,0]
    assert eigenvalue_count("4.6") == 3 and upper*arb("0.6") < arb("4.6")
    bmin = arb("0.319")
    assert j01/upper > bmin
    assert 4*arb.pi()**2/(1-bmin)**2-1/(4*bmin**2)>upper**2
    bmax = arb("0.6")
    assert arb.pi()**2/(1-bmax)**2-1/(4*bmax**2)>upper**2
    lower_root = arb("7.5357")
    assert det_at_radius(j11,lower_root,3) > 0
    assert det_at_radius(j11,upper,3) < 0
    # A second positive zero of the scaled annular solution before upper
    # would violate the second-radial comparison on (j11/upper,1).
    assert j11/upper > bmin

    # Finite delta-ring strength giving the exact t-level multiplicity four.
    a = j11/t
    d3 = det_at_radius(j11,t,3)
    strength = -2*t.bessel_j(3)/(arb.pi()*a*j11.bessel_j(3)*d3)
    # With the positive-inner-slope determinant D(s)=J3(s)Y3(t)-Y3(s)J3(t),
    # D(s) has derivative -2J3(t)/(pi*s*J3(s)) after subtracting J3'/J3.
    assert strength > 0
    print("Finite delta-ring strength at the exact j12 m=1/m=3 crossing:",strength.str(10))
    print("First hard split crossing satisfies 7.5357 < k_split < 7.536.")
    left, stop = Fraction(7), Fraction(7536,1000)
    boxes = 0
    while left < stop:
        right = min(stop,left+Fraction(1,40))
        assert certify_box(left,right,7)
        boxes += 1
        left = right
    print("14 cyclic pressure signs certified throughout [7,7.536] in",boxes,"boxes.")


if __name__ == "__main__":
    main()
