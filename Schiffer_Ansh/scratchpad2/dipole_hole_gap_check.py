"""Certify a ninth Dirichlet eigenvalue bound for arbitrarily placed holes."""

from flint import arb, ctx

from atlas_endpoint_check import root_box
from disk_frequency_atlas_check import eigenvalue_count


def radial_integrals(radius, k):
    z = radius * k
    return [
        radius**2 / 2 * (z.bessel_j(n)**2 - z.bessel_j(n-1)*z.bessel_j(n+1))
        for n in range(3)
    ]


def check_hole(k, gap, radius_string, gain_string, boxes):
    radius, gain = arb(radius_string), arb(gain_string)
    delta = 2*k*gain + gain**2
    threshold = delta / (gap-delta)
    norm_squared = arb.pi() / 2 * k.bessel_j(0)**2
    i0, i1, i2 = radial_integrals(radius, k)
    step = (1-radius) / boxes
    lower = arb(1)
    for index in range(boxes):
        midpoint = (index + arb(1)/2) * step * k
        # Integer-order integral formulas give |J_n'| <= 1.
        radius_error = (step*k/2).upper()
        bessel = [arb(midpoint.bessel_j(n), radius_error) for n in range(4)]
        j0, j1, j2, j3 = bessel
        cosine = (2*i0*abs(j1).abs_lower()**2
                  + i1*abs(j0-j2).abs_lower()**2
                  + i2*abs(j1-j3).abs_lower()**2)
        sine = (i1*abs(j0+j2).abs_lower()**2
                + i2*abs(j1+j3).abs_lower()**2)
        box_bound = min(cosine.lower(), sine.lower()) * arb.pi() / norm_squared
        lower = min(lower, box_bound.lower())
    print(f"radius {radius_string}, gain {gain_string}, {boxes} center intervals")
    print("mass lower bound", lower.str(8), "required", threshold.str(8))
    assert lower > threshold


def check_area(k, gap):
    """Bound the area needed to capture a specified amount of normalized mass."""
    norm = (arb.pi()/2).sqrt() * abs(k.bessel_j(0))
    boxes = 4000
    angular_samples = [
        (arb("0.001"), arb(0)), (arb("0.0015"), arb(0)),
        (arb("0.002"), arb(0)), (arb("0.0025"), arb(0)),
        (arb("0.003"), arb(0)), (arb("0.004"), arb(0)),
        (arb("0.006"), arb(0)), (arb("0.01"), arb(0)),
    ]
    for index in range(boxes):
        midpoint = k*(2*index+1)/(2*boxes)
        bessel = arb(midpoint.bessel_j(1), (k/(2*boxes)).upper())
        amplitude = (bessel.abs_lower()/norm).lower()
        radial_area = arb(2*index+1)/(2*boxes**2)
        for probe, (level, total_area) in enumerate(angular_samples):
            angle = 2*arb.pi()
            if amplitude > level:
                angle = 4*(level/amplitude).asin()
            angular_samples[probe] = (level, total_area + radial_area*angle)
    for gain_string, area_string in [
        ("0.00000001","0.03"), ("0.0000001","0.056"), ("0.000005","0.179"),
    ]:
        gain = arb(gain_string)
        delta = 2*k*gain + gain**2
        threshold = delta/(gap-delta)
        bounds = [((area+threshold/level**2).upper(), level)
                  for level, area in angular_samples]
        best, level = min(bounds, key=lambda pair: pair[0])
        print(f"gain {gain_string}, omitted area sufficient", best.str(8),
              "level", level.str(6))
        assert best < arb(area_string)


def check_continua(k, gap):
    norm = (arb.pi()/2).sqrt() * abs(k.bessel_j(0))
    assert k/(2*norm) < 10
    a = root_box("3.8317059", "3.8317060", 1) / k
    length = arb("0.000003")
    green_energy = ((2/length).log()+arb(3)/2)/(2*arb.pi())
    boxes = 2000
    for gain_string, distance_string, level_string in [
        ("0.00000001", "0.017", "0.00156"),
        ("0.0000001", "0.03", "0.00485"),
        ("0.000005", "0.08", "0.03411"),
    ]:
        gain, distance, level = map(arb, (gain_string, distance_string, level_string))
        delta = 2*k*gain + gain**2
        energy = delta*(1+k**2/gap)/(1-delta/gap)
        assert 10*length+(energy*green_energy).sqrt() < level
        lower = arb(1)
        for left, right in [(distance,a-distance),(a+distance,1-distance)]:
            step = (right-left)/boxes
            for index in range(boxes):
                r = left + step*(2*index+1)/2
                j1 = arb((k*r).bessel_j(1), (k*step/2).upper())
                bound = j1.abs_lower() * distance / ((r+step/2)*norm)
                lower = min(lower, bound.lower())
        assert lower > level
        print("gain", gain_string, "component diameter >= 0.000006, tube",
              distance_string, "exterior amplitude", lower.str(7), "required", level_string)


def main():
    ctx.prec = 128
    k = root_box("7.0155866", "7.0155867", 1)
    assert eigenvalue_count("7.58") == 10
    gap = arb("7.58")**2 - k**2
    check_hole(k, gap, "0.035", "0.00000001", 1000)
    check_hole(k, gap, "0.05", "0.0000001", 1000)
    check_hole(k, gap, "0.1", "0.000005", 1000)
    check_area(k, gap)
    check_continua(k, gap)


if __name__ == "__main__":
    main()
