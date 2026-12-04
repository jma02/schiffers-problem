"""Check a quantitative spectral gap for each disconnected dipole-cell graph."""

from flint import arb, ctx

from atlas_endpoint_check import root_box
from disk_frequency_atlas_check import eigenvalue_count


def stronger_ninth_cut_gap(k, a):
    mu = k**2
    assert eigenvalue_count("7.58") == 10
    assert arb("7.58")**2 > mu+3 and 16/a**2 > mu+3
    assert 4*arb.pi()**2/(1-a)**2-1/(4*a**2) > mu+3
    height = arb("0.2")
    assert (arb("0.48")**2 + height**2).sqrt() < a < arb("0.55")
    assert (arb("0.90")**2 + height**2).sqrt() < 1
    radial_masses = []
    for start, stop in [("0","0.48"),("0.55","0.90")]:
        start, stop = arb(start), arb(stop)
        boxes = 1500
        step = (stop-start)/boxes
        mass = arb(0)
        for i in range(boxes):
            r = start + (i+arb(1)/2)*step
            j1 = arb((k*r).bessel_j(1),(k*step/2).upper())
            mass += 2*step*j1.abs_lower()**2
        radial_masses.append(mass.lower())
    inner, outer = radial_masses
    denominator = min((inner+outer/2).lower(), (outer+inner/2).lower())
    trace_bound = 1/(3*height)+2*((1+mu/3)/3).sqrt()
    dipole_mass = arb.pi()/4*k.bessel_j(0)**2
    gain = arb("0.019")
    delta = 2*k*gain+gain**2
    contradiction = delta*(arb(1)/3+dipole_mass*trace_bound/denominator)
    assert contradiction < 1
    allowed_loss = (gain-arb("0.00000001"))/(k+gain)
    link = arb("0.00025")
    assert arb(114).sqrt()*link < allowed_loss
    print("All complete cuts <=8 through j12+0.019; contradiction",contradiction.str(8))
    print("Spanning tree individual-interface trace >0.00025;",
          "allowed projection loss", allowed_loss.str(8))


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
    stronger_ninth_cut_gap(k, a)


if __name__ == "__main__":
    main()
