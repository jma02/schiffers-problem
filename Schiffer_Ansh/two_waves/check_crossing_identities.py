"""Cross-check identities (5), (8), the two recurrences and the point-source
elimination. Run with Python and python-flint. These are checks of algebra,
not a finite verification of the scattering theorem."""
from math import factorial
from flint import arb, acb, ctx


def check_identities():
    ctx.prec = 224
    for radius in map(arb, (14, 20, 35)):
        def g(k):
            return factorial(k)*(2/radius)**k*radius.bessel_j(k)

        def h(k):
            return (radius/2)**k*acb(radius.bessel_j(k), radius.bessel_y(k))/factorial(k-1)

        for k in (3, 18, 61, 111):
            assert (g(k-1) - g(k) + radius**2*g(k+1)/(4*k*(k+1))).contains(0)
            assert (h(k+1) - h(k) + radius**2*h(k-1)/(4*k*(k-1))).contains(0)

    a, b, R = map(arb, (14, 20, 35))
    lam = a/b
    for m in (-20, -1, 1, 20):
        for ell in (30, 82):
            N = ell + m

            def y(r):
                return -arb.pi()*(r/2)**N * r.bessel_y(N)/factorial(N-1)

            def reg(r):
                return factorial(N)*(2/r)**N*r.bessel_j(N)

            # Coefficients obtained directly by eliminating the Y solution.
            assert (y(a)*b.bessel_y(N)-lam**N*y(b)*a.bessel_y(N)).contains(0)
            D = y(a)*b.bessel_j(N)-lam**N*y(b)*a.bessel_j(N)
            assert (D - (b/2)**N/factorial(N) *
                    (y(a)*reg(b)-lam**(2*N)*y(b)*reg(a))).contains(0)
            H = acb(R.bessel_j(N), R.bessel_y(N))
            Hnorm = (R/2)**N*H/factorial(N-1)
            B = Hnorm/N*(y(a)*reg(b)*(b/R)**N -
                         y(b)*reg(a)*(lam**2*b/R)**N)
            assert (D*H-B).contains(0)
            assert not B.contains(0)

    for j in (1, 20):
        # Solve the original two complex rows for a single mode pair.
        c = acb(2, 3)
        B = (b/R)**j
        Y = (B*c - c.conjugate()/B)/(lam**(-j) - lam**j)
        X = B*c + lam**j*Y
        v, w = j*(a*R/b**2).log(), j*(R/b).log()
        assert (X.real - v.sinh()/w.sinh()*Y.real).contains(0)
        assert (X.imag - v.cosh()/w.cosh()*Y.imag).contains(0)
        assert X.real*Y.real > 0 and X.imag*Y.imag > 0
    print("All recurrence, radial elimination and source coefficient checks passed.")


def check_diffraction():
    """Compare the expansion with actual outgoing radial waves at two radii."""
    ctx.prec = 224
    i = acb(0, 1)
    pi = arb.pi()
    for order in (0, 1, 4, 20):
        errors = []
        for radius in map(arb, (10000, 20000)):
            H = acb(radius.bessel_j(order), radius.bessel_y(order))
            phase = radius - order*pi/2 - pi/4
            target = H * (pi*radius/2).sqrt() * (-i*phase).exp()
            term = acb(1)
            partial = term
            for h in range(1, 5):
                term = term * i * (4*order**2 - (2*h-1)**2) / (8*h*radius)
                partial = partial + term
            errors.append(abs(target - partial))
        # Leading remainder after four corrections has order R^(-5).
        assert 31 < errors[0]/errors[1] < 33

    # The forced moments cancel the propagation factor in (5) at t=1.
    for h in range(1, 9):
        coefficient = acb(0)
        for q in range(h+1):
            moment = -(i**q) * factorial(2*q) / (2**q * factorial(q))
            coefficient += ((-i/2)**(h-q) / factorial(h-q)
                            * moment / factorial(2*q))
        assert coefficient.contains(0)
    print("Outgoing phase, remainder ratios and moment cancellations passed.")


if __name__ == "__main__":
    check_identities()
    check_diffraction()
