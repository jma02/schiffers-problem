"""Algebra and finite lattice tests for sharp-cost-of-preparing-two-waves.md.

The numerical test concerns the leading coefficient map, not a scattering solve.
It uses an unsmoothed positive part, no baseline, and just the plane-wave
cancellation terms. Its comparison cost at finite M is 4+2/M.
"""
import math
from fractions import Fraction
import numpy as np
import sympy as S


def constants():
    t = S.symbols("t", real=True)
    mean = S.integrate(S.cos(t)**2, (t, -S.pi/2, S.pi/2))/(2*S.pi)
    assert mean == S.Rational(1, 4)
    assert 4*mean == 1 and 16*mean == 4
    l, D, R, M = S.symbols("l D R M", positive=True)
    one_square = D*R*M*mean*(2/S.pi)*(2*S.pi*l)
    lower = D*R/M * (2*l*M)**2/(2*one_square)
    assert S.simplify(lower-2*l) == 0
    assert S.simplify(lower.subs(l, 2)) == 4
    assert S.simplify(lower.subs(l, 4)) == 8
    # Positive-order factors versus the two negative-order factors.
    for q in (32, 64, 128, 1024):
        for j in (1, 20):
            ratio = Fraction(math.factorial(q-j), math.factorial(q+1))
            assert ratio <= Fraction(1, (q-j+1)**(j+1))
    print("Exact positive-part cost, interval constants and factorial powers passed")


def dirichlet(M, angle):
    a = (angle + np.pi) % (2*np.pi) - np.pi
    return (2*M+1)*np.sinc((2*M+1)*a/(2*np.pi))/np.sinc(a/(2*np.pi))


def lattice(R, M, directions):
    density = 2/math.sqrt(3)
    kappa = math.sqrt(2/math.pi)*np.exp(-1j*np.pi/4)
    cost = 0.
    response = np.zeros(2)
    count = 0
    # Rows of the triangular lattice shifted by half a unit on odd rows.
    limit = math.ceil(4*R/math.sqrt(3))
    for start in range(-limit, limit+1, 32):
        row = np.arange(start, min(start+32, limit+1))[:, None]
        x = np.arange(-2*R-1, 2*R+1)[None, :] + .5*(row % 2)
        y = np.broadcast_to((math.sqrt(3)/2)*row, x.shape)
        r = np.hypot(x, y)
        keep = (r >= R) & (r < 2*R)
        x, y, r = x[keep], y[keep], r[keep]
        theta = np.arctan2(y, x)
        count += len(r)
        amplitudes, dual = [], []
        for alpha in directions:
            phase = r+math.cos(alpha)*x+math.sin(alpha)*y
            kernel = dirichlet(M, theta-alpha-np.pi)
            b = kernel/(1j*kappa)
            amplitudes.append(4*np.maximum(0, np.real(b*np.exp(-1j*phase))))
            dual.append(np.real(1j*kappa*np.exp(1j*phase))*kernel/np.sqrt(r))
        eta = sum(amplitudes)/(2*np.pi*density*R*np.sqrt(r))
        assert np.all(eta >= 0)
        cost += density*R/M*np.sum(eta**2)
        for j in range(2):
            response[j] += np.sum(eta*dual[j])/(2*M+1)
    assert abs(count/(3*np.pi*R**2*density)-1) < .01
    # The cross terms between the two directions need not yet be small.
    assert np.isfinite(cost) and np.all(np.isfinite(response))
    print(f"R={R:4d} M={M} cost/(4+2/M)={cost/(4+2/M):.6f} "
          f"mean cancellations={response[0]:.6f}, {response[1]:.6f}")


if __name__ == "__main__":
    constants()
    for pair in ((0, math.pi), (0, math.pi/2)):
        print("Angles", pair)
        for R, M in ((64, 2), (256, 3), (1024, 4)):
            lattice(R, M, pair)
