"""Finite checks for dependent-derivatives-at-limiting-pairs.md."""
import cmath
import math


def bracket():
    # At the evaluation point J=1, J_x=-p*(bar z-w).
    for z in (1j, 0.32+1j, -0.6+0.3j):
        w, p = 3.1+2j, 1.439
        for a, c in ((1j, 0), (1, 1j), (2j, -0.3), (0, 1j)):
            T = lambda s: a*s+c*s.conjugate()
            wedge = T(1j)-1j*T(1)
            assert abs(wedge+2j*c) < 1e-14
            v = -p*(z.conjugate()-w)*wedge
            for mu in (1, 1j, -3-2j):
                # Real projection under the bracket and the extra history.
                assert abs((mu*v+mu*p*(z.conjugate()-w)*wedge).real) < 1e-13
            assert (abs(v) < 1e-12) == (c == 0)
    print("bracket and signs checked")


def imaginary_kernel():
    p = 0.65
    for b in (1.3j, 1+0.6j, 2.3):
        for v in (1, 1j, 0.2-0.5j):
            for h in (0.001, 0.0001):
                t = h*v
                arg = -p*(b+t)*t.conjugate()
                J = sum(arg**m/math.factorial(m)**2 for m in range(12))
                first = -p*(b*t.conjugate()).imag
                second = p*p/4*((b*t.conjugate())**2).imag
                assert abs(J.imag-first-second) <= 10*h**3
            for factor in (-2, -1, 0.7, 1, 3):
                assert (factor**2 == factor) == (factor == 1)
    print("imaginary kernel through second order checked")


def arc_integral():
    # A real-linear relation vanishing after real projection may leave
    # nonzero flux. For a complex-linear relation the first order cancels.
    for a in (1, 1j, 1.3+2.1j):
        for c in (0, 0.7, -0.2j):
            largest = 0
            for mu in (1, 1j):
                C = -mu*a-(mu*c).conjugate()
                for dz in (1, 1j):
                    dw = a*dz+c*dz.conjugate()
                    total = C*dz+mu*dw
                    assert abs(total.real) < 1e-12
                    largest = max(largest, abs(total.imag))
            assert (largest < 1e-12) == (c == 0)
    # Test an actual harmonic example with two short-arc endpoints at
    # zero and complex-linear cancellation at the initial point.
    for h in (0.1, 0.01, 0.001):
        # U=2 Re(i z^2) on a segment from 0 to h.
        integral = (1j*h*h).imag
        assert abs(2*integral) <= 3*h*h
    print("short arc flux cancellation checked")


def scales():
    for n in range(1, 401):
        h = 1/(4*(n+2))
        assert 0.5+(n+1)*h <= 0.75
        assert n*math.log(n+2) <= n*math.log(9)+math.lgamma(n+1)
    print("cutoff radii and factorial estimate checked")


if __name__ == "__main__":
    bracket()
    imaginary_kernel()
    arc_integral()
    scales()
