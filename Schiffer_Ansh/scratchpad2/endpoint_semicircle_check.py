"""Enclose the disk conormal on both quarters at the second J1 zero."""

from flint import acb, arb, ctx


def verify_frequency(k, report=False):
    cutoff = 36
    ys = [k.bessel_y(n) for n in range(cutoff + 1)]
    assert ys[-1] < ys[-2] < 0 and 2 * cutoff / k - 1 > 8
    tail = (2 * arb(8)/7) / abs(ys[-1])
    assert tail < arb("1e-17")
    # Use a symmetric interval in each coordinate of the complex tail.
    tail_box = acb(arb(0, tail), arb(0, tail))
    powers = [acb(1), acb(0, 1), acb(-1), acb(0, -1)]
    coeff = [(1 if n == 0 else 2) * powers[n % 4] / acb(k.bessel_j(n), ys[n])
             for n in range(cutoff)]
    for ids in ((7, 9, 11), (15, 17, 22)):
        vals = []
        for j in ids:
            theta = j * arb.pi() / 24
            vals.append(tail_box + sum(c*(n*theta).cos() for n,c in enumerate(coeff)))
        dets = []
        for a, b in zip(vals, vals[1:]+vals[:1]):
            det = a.real*b.imag-a.imag*b.real
            dets.append(det)
            # Clockwise origin-containing triangle, distance of each edge >0.6.
            assert -det > arb(3)/5 * abs(b-a)
        if report:
            print(ids, [d.str(10) for d in dets])

    # Scalar real projections are parameterized modulo pi, as changing the
    # overall sign preserves the alternating count. All sample points below
    # are strictly interior to the half-circle (the reflection endpoints are
    # excluded), so their reflected copies are distinct.
    half_samples = []
    for index in range(1, 48):
        theta = index * arb.pi()/48
        half_samples.append(tail_box + sum(c*(n*theta).cos() for n,c in enumerate(coeff)))
    phase_boxes = 48
    minimum_changes = 48
    maximum_changes = 0
    for index in range(phase_boxes):
        phase = (index*arb.pi()/phase_boxes).union((index+1)*arb.pi()/phase_boxes)
        rotation = acb(0,phase).exp()
        signs = []
        for z in half_samples:
            projection = (rotation*z).real
            if projection > arb(".02"):
                signs.append(1)
            elif projection < arb("-.02"):
                signs.append(-1)
        changes = sum(a != b for a,b in zip(signs,signs[1:]))
        minimum_changes = min(minimum_changes, changes)
        maximum_changes = max(maximum_changes, changes)
    assert minimum_changes >= 6 and maximum_changes >= 7
    if report:
        print("All phase boxes have at least", minimum_changes,
              "certified half-circle sign reversals; one has",
              maximum_changes)


def main():
    ctx.prec = 160
    lo = arb(7015586669815)/10**12
    hi = arb(7015586669816)/10**12
    assert arb(4).bessel_j(1) < 0 and lo.bessel_j(1) < 0 < hi.bessel_j(1)
    assert 4 < lo < hi < 3*arb.pi()
    verify_frequency(lo.union(hi), report=True)
    # An explicit robust band on both sides of the endpoint.
    radius = arb(1)/10**6
    start, end = lo-radius, hi+radius
    pieces = 32
    for i in range(pieces):
        left = start+(end-start)*i/pieces
        right = start+(end-start)*(i+1)/pieces
        verify_frequency(left.union(right))
    assert 2/arb.pi()*arb(3)/5 > arb(".38")
    print("Every unit real projection has both signs with margin >0.38 "
          "on every semicircle throughout the stated band.")


if __name__ == "__main__":
    main()
