"""Quantitative dipole separation for outer-boundary-attached nodal domains."""

from flint import arb, ctx

from atlas_endpoint_check import root_box
from disk_frequency_atlas_check import eigenvalue_count


def main():
    ctx.prec = 128
    t = root_box("7.0155866", "7.0155867", 1)
    j01 = root_box("2.4048255", "2.4048256", 0)
    assert eigenvalue_count("7.58") == 10
    gap = arb("7.58")**2-t**2
    norm = (arb.pi()/2).sqrt()*abs(t.bessel_j(0))
    lipschitz = t/(2*norm)
    level = arb("0.225")
    # Each of the four loops has two points at the chosen radius whose
    # horizontal separation exceeds 1/2, so its length exceeds one.
    for radius in (arb("0.3"),arb("0.75")):
        amplitude = abs((t*radius).bessel_j(1))/norm
        assert 2*radius*(1-(level/amplitude)**2).sqrt() > arb(1)/2

    boxes = 8000
    area = arb(0)
    for n in range(boxes):
        r = arb(2*n+1)/(2*boxes)
        j1 = arb((t*r).bessel_j(1), (t/(2*boxes)).upper())
        amplitude = (j1.abs_lower()/norm).lower()
        angle = 2*arb.pi()
        if amplitude > level:
            angle = 4*(level/amplitude).asin()
        area += angle*arb(2*n+1)/(2*boxes**2)
    print("sublevel area upper bound", area.upper().str(8))
    # Uniform linear scaling of lambda_7 clustering all the way down to mu.
    delta_max = 2*t*arb("0.00000001")+arb("0.00000001")**2
    ratio = arb(21500)
    scaling_norm = (1-delta_max/gap).sqrt()
    scaling_l2 = ((delta_max/gap).sqrt()+1/ratio.sqrt())/scaling_norm
    scaling_gradient = ((delta_max*(1+t**2/gap)).sqrt()+t/ratio.sqrt())/scaling_norm
    assert lipschitz*scaling_l2*(scaling_l2+scaling_gradient) < level**3/3
    assert 1+t**2*ratio/(t**2-ratio*delta_max) < 21600
    print("uniform lambda7 > mu-21500*delta; squared H^-1 defect <= 21600*delta")
    for gain_string, separation_string in [
        ("0.00000001","0.003"), ("0.0000001","0.04"), ("0.000005","6")
    ]:
        gain, separation = arb(gain_string), arb(separation_string)
        delta = 2*t*gain+gain**2
        assert area < 3*arb.pi()*(j01/(t+gain))**2
        normalization = (1-delta/gap).sqrt()
        l2_error = ((delta/gap).sqrt()+(delta/separation).sqrt())/normalization
        gradient = ((delta*(1+t**2/gap)).sqrt()
                    + t*(delta/separation).sqrt())/normalization
        bound = lipschitz*l2_error*(l2_error+gradient)
        assert bound < level**3/3
        print("gain",gain_string,"lambda7 must exceed mu minus",separation_string,
              "integrated error <", bound.upper().str(8),
              "required", (level**3/3).str(8))


if __name__ == "__main__":
    main()
