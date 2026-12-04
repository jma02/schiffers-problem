"""Check a quantitative spectral gap for each disconnected dipole-cell graph."""

from flint import arb, ctx

from atlas_endpoint_check import root_box
from disk_frequency_atlas_check import eigenvalue_count


def main():
    ctx.prec = 160
    k = root_box("7.0155866", "7.0155867", 1)
    b = root_box("3.8317059", "3.8317060", 1)
    a = b / k
    mu = k**2
    assert eigenvalue_count("7.1") == 10
    assert eigenvalue_count("4") == 3
    assert arb("7.1")**2 > mu + 1
    assert 16 / a**2 > mu + 1
    assert 4 * arb.pi()**2 / (1 - a)**2 - 1 / (4 * a**2) > mu + 1
    assert mu < 50
    # The active rectangles sit in the intended half-pieces geometrically.
    assert (arb("0.3")**2 + arb("0.05")**2).sqrt() < a
    assert a < arb("0.7")
    assert (arb("0.8")**2 + arb("0.05")**2).sqrt() < 1

    # Integer-order Bessel integral implies |J'_1|<=1 on the real line.
    pieces = 16
    for left in (arb("0.2"), arb("0.7")):
        half_step = arb(1) / (20 * pieces)
        for index in range(pieces):
            midpoint = left + (2 * index + 1) * half_step
            assert abs((k * midpoint).bessel_j(1)) - k * half_step > arb("0.2")

    trace_ratio = arb(46) / arb("0.004")
    coefficient_bound = trace_ratio * (1 + (1 + arb(2).sqrt())**2)
    assert coefficient_bound < 80000
    gain = arb(8) / 10**7
    delta = 2 * k * gain + gain**2
    assert 80001 * delta < 1
    assert 3 / a < 14 and 6 / (1-a) < 14 and 2*a > 1
    link_projection_loss = 5*arb(10).sqrt()*arb("0.000000007")
    allowed_loss = (gain-arb("0.00000001"))/(k+gain)
    assert link_projection_loss < allowed_loss
    print("All disconnected cuts have <=8 modes through j_(1,2)+0.0000008.")
    print("Three-cell remainders have <=6 modes. Normalized contradiction bound:",
          (80001 * delta).str(9))
    print("Spanning tree link threshold 7e-9, projection loss", link_projection_loss.str(8),
          "allowed", allowed_loss.str(8))


if __name__ == "__main__":
    main()
