"""Certify the angular and radial tolerances for a nearly screened circle."""

from flint import arb, ctx

from disk_frequency_atlas_check import eigenvalue_count


def main():
    ctx.prec = 160
    b0, b1 = arb("0.465"), arb("0.475")
    k, cut = arb("7.536"), arb(8)
    pi = arb.pi()
    # The inner disk has at most one eigenvalue up to frequency 8.
    assert cut*b1 < arb("3.81") and eigenvalue_count("3.81") == 1
    # The outer annulus has at most its first radial mode, in every order.
    second = 4*pi**2/(1-b0)**2-1/(4*b0**2)
    assert second > cut**2
    # The left-Dirichlet order-four fundamental solution has positive
    # slope at b0 and positive sign at the outer endpoint, hence no roots.
    x0 = cut*b0
    det = x0.bessel_j(4)*cut.bessel_y(4)-x0.bessel_y(4)*cut.bessel_j(4)
    assert det > 0
    # A(b), the squared angular-trace-to-area harmonic-lift constant,
    # increases in b by its positive integral representation.
    log_radius = -b1.log()
    lift = (1-b1**2*(1+2*log_radius))/(4*log_radius**2)
    assert lift < arb("0.20")
    heat = k**2*arb(1).exp()/(4*pi)
    assert heat.sqrt() < arb("3.51")
    allowed = (1-k/cut)**2
    h, missed = arb("0.00005"), arb("0.0001")
    global_error = lift*(k**2*h/(b0-h)+2*pi*heat*missed)
    assert global_error < allowed
    h, arc, marked = arb("0.00001"), arb("0.000002"), arb("0.25")
    local_error = lift*2*k**2/marked*(h/(b0-h)+2*pi*arc)
    assert local_error < allowed
    print("Order-four annulus determinant:", det.str(12))
    print("Second radial lower eigenvalue:", second.str(12))
    print("Squared harmonic-lift norm bound:", lift.str(12))
    print("Relative squared error budget:", allowed.str(12))
    print("Global marked-ray test:", global_error.str(12))
    print("Local marked-ray test:", local_error.str(12))


if __name__ == "__main__":
    main()
