"""Interval Sturm transfer for material blocking complementary angular gaps."""

from flint import arb, ctx

from radial_transfer_check import angular_disk_counts


def bessel_basis(order, x):
    j, y = x.bessel_j(order), x.bessel_y(order)
    jp = order*j/x-x.bessel_j(order+1)
    yp = order*y/x-x.bessel_y(order+1)
    return j, y, jp, yp


def propagate(order, x0, x1, value, slope):
    j, y, jp, yp = bessel_basis(order, x0)
    inverse_wronskian = arb.pi()*x0/2
    a = inverse_wronskian*(yp*value-y*slope)
    b = inverse_wronskian*(j*slope-jp*value)
    j, y, jp, yp = bessel_basis(order, x1)
    return a*j+b*y, a*jp+b*yp


def radial_wall_value(k, order, belt_order, left, right):
    x0, x1 = k*left, k*right
    value, _, slope, _ = bessel_basis(order, x0)
    value, slope = propagate(belt_order, x0, x1, value, slope)
    return propagate(order, x1, k, value, slope)[0]


def main():
    ctx.prec = 160
    k = arb("7.536")
    assert angular_disk_counts("7.536") == [2,2,1,1,0]
    # The second order-3/2 zero of sin(x)-x*cos(x) exceeds k.
    assert 2*arb.pi() < k and k < 5*arb.pi()/2
    assert k.sin()-k*k.cos() < 0
    for left, right, belt_order in [
        ("0.15", "0.30", "1.8"),
        ("0.10", "0.31", "1.65"),
        ("0.20", "0.25", "3"),
        ("0.30", "0.35", "3"),
        ("0.15", "0.30", "2"),
    ]:
        args = (arb(belt_order), arb(left), arb(right))
        mode_one = radial_wall_value(k, 1, *args)
        mode_four = radial_wall_value(k, 4, *args)
        assert mode_one < 0 and mode_four > 0
        print(f"Radii [{left},{right}], maximum angle 180/{belt_order} degrees:")
        print("  Order 1 rim value", mode_one.str(12))
        print("  Order 4 rim value", mode_four.str(12))
    # At this smaller frequency the threefold maximum gap also suffices.
    k_three = arb("7.501")
    args = (arb("1.5"), arb("0.04"), arb("0.334"))
    mode_one = radial_wall_value(k_three, 1, *args)
    mode_four = radial_wall_value(k_three, 4, *args)
    assert mode_one < 0 and mode_four > 0
    print("At 7.501, radii [0.04,0.334], maximum angle 120 degrees:")
    print("  Order 1 rim value", mode_one.str(12))
    print("  Order 4 rim value", mode_four.str(12))


if __name__ == "__main__":
    main()
