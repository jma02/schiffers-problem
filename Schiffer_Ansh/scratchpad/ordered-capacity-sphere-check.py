"""Certified one-angle checks for nested sound-soft spheres, in the k=1 convention.

Requires python-flint. The sign of the radial derivative checks where universal
ordering of the real backscatter reading ceases to hold.
"""
from flint import acb, arb, ctx
from math import prod

LAST_ORDER = 22


def far_field(radius, cosine):
    """Return the finite complex series and the absolute bound on its tail."""
    r, mu = arb(radius), arb(cosine)
    total = acb(0)
    last, current = arb(0), arb(1)
    for ell in range(LAST_ORDER + 1):
        order = arb(ell) + arb(1) / 2
        j, y = r.bessel_j(order), r.bessel_y(order)
        total += acb(0, 1) * (2 * ell + 1) * current * j / acb(j, y)
        last, current = current, ((2 * ell + 1) * mu * current - ell * last) / (ell + 1)
    return total, r * derivative_tail(r)


def negative_real_radial_slope(radius, cosine):
    r, mu = arb(radius), arb(cosine)
    total = arb(0)
    last, current = arb(0), arb(1)
    for ell in range(LAST_ORDER + 1):
        order = arb(ell) + arb(1) / 2
        h = (arb.pi() / (2*r)).sqrt() * acb(r.bessel_j(order), r.bessel_y(order))
        total -= (2*ell + 1) * current * (1 / (r*h)**2).real
        last, current = current, ((2*ell + 1)*mu*current - ell*last) / (ell + 1)
    return total + arb(0, derivative_tail(r))


def derivative_tail(r):
    # Positive coefficients of the exact finite polynomial r^2 |h_ell(r)|^2
    # give a lower bound ((2 ell - 1)!!)^2/r^(2 ell). |P_ell(mu)| <= 1.
    ell = LAST_ORDER + 1
    first = (2*ell+1)*r**(2*ell)/prod(range(1,2*ell,2))**2
    ratio = (2*ell+3)*r*r/(2*ell+1)**3
    assert ratio < 1
    return first/(1-ratio)


def main():
    ctx.prec = 160
    t = arb(1)/50
    radius_error = t*(6+(1+3*t)/(1-3*t))
    interaction = 2*arb.pi()**2/(3*(1-3*t)*197)
    array_error = radius_error + (arb(3)/2)*(1+(arb(1)/3+t)/(1-3*t))*interaction/(1-interaction)
    slab_phase = arb(1)/2+3*t
    slab_error = 3*t*(1+(arb(1)/3+t)/(1-3*t))
    slab_margin = (2*slab_phase).cos()-2*slab_error*(slab_phase.cos()+slab_phase.sin())
    assert interaction < arb(".036") and array_error < arb(".221")
    assert (1-array_error)**2 > arb(".60") and slab_margin > arb(".20")
    print("array, slab sufficient margins", ((1-array_error)**2).str(12), slab_margin.str(12))
    aperture_sum = arb(1)/40
    tau = 2*t/(1-3*t)
    sigma = tau*aperture_sum
    own = (arb(1)/3+t)/(1-3*t)
    beam_error = radius_error + (arb(3)/2)*(1+own)*sigma/(1-sigma)
    off_diagonal = (1+beam_error)*(arb(3)/2)*(1+own)*(aperture_sum + sigma*(1+aperture_sum)/(1-sigma))
    multiple_margin = (1-beam_error)**2-off_diagonal
    assert multiple_margin > arb(".65")
    print("minimum mixed-order cluster norm coefficient", multiple_margin.str(12))
    for r in (".09", ".48", ".49", ".50"):
        s = negative_real_radial_slope(r, -1)
        print("radial slope of minus real backscatter", r, s.str(12))
        if r in (".09", ".48", ".49"):
            assert s > 0
        else:
            assert s < 0
    # Outer sphere at the origin, inner center at eta*(b-a)*d, strictly nested.
    for a, b, eta in ((".04", ".09", ".7"),(".08999", ".09", ".7"), (".48", ".50", "0")):
        a, b, eta = arb(a), arb(b), arb(eta)
        x = b
        epsilon = x*(6+(1+3*x)/(1-3*x)) if x < arb("0.1") else None
        if epsilon is not None:
            floor = (1-epsilon)**2 if epsilon <= arb("0.5") else arb(1)/2-epsilon**2
        for mu in (-1, 0, 1):
            fd, ed = far_field(b, mu)
            fk, ek = far_field(a, mu)
            shifted = (acb(0,1)*eta*(b-a)*(1-mu)).exp()*fk
            signed = (shifted-fd).real/(b-a) + arb(0,(ed+ek)/(b-a))
            if epsilon is not None:
                assert signed > floor
            print("radii, cosine, capacity-normalized signed reading", a.str(5), b.str(5), mu, signed.str(12))


if __name__ == "__main__":
    main()
