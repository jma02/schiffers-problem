"""Finite checks for the moving-host comparison. Requires numpy."""
from math import sqrt, pi, log
import numpy as np


def cauchy():
    # Test the two independent data and the Wronskian at both types
    # of vertical frequency, including the zero frequency.
    count = 0
    for xi in (0., .72, 1., 1.1, 2., 3.):
        gamma = np.sqrt(1-xi**2+0j)
        for y in (-1.2, -.42, 0., .01, .6, 1.35):
            C = np.cos(gamma*y)
            S = y if not gamma else np.sin(gamma*y)/gamma
            dC, dS = -gamma**2*S, C
            assert abs(C*dS-S*dC-1) < 1.e-11
            if y == 0:
                assert (C, dC, S, dS) == (1, 0, 0, 1)
            count += 1
    print("Cauchy transfers including evanescent frequencies:", count)


def plateau():
    # A finite-smoothness test with a genuine Fourier plateau about zero.
    # sin(Bx)/(pi x) times sinc(bx)^12 has a flat Fourier transform
    # for |frequency| < B-12b and enough moments for this check.
    X = np.arange(-160., 160., 1./32)
    dx = X[1]-X[0]
    B, b = 4., .18
    a0 = B/pi*np.sinc(B*X/pi)*np.sinc(b*X/pi)**12
    alpha = .27
    a = np.exp(-1j*alpha*X)*a0
    for delta in (-.15, 0., .19):
        values = a*np.exp(1j*(alpha+delta)*X)
        for degree in range(4):
            moment = dx*sum(values*X**degree)
            assert abs(moment-float(degree == 0)) < 2.e-10
    # A real displacement changes the leading scaled normal trace
    # by a purely imaginary quantity after demodulation.
    g = -.6*X**2*(1+.2*np.sin(X))
    beta = sqrt(1-alpha**2)
    term = dx*sum(a*g*(-2j*beta*np.exp(1j*alpha*X)))
    assert abs(term.real) < 1.e-12
    # The extracted value differs from the center by second order.
    for k in (32, 128, 512, 2048):
        reflected = (1+.3*X/k)*np.exp(1j*((alpha+.1/sqrt(k))*X+.2*X**2/k))
        assert abs(dx*sum(a*reflected)-1.) < .2/k**2
    print("Plateau moments, moving phase and real-part cancellation passed")


def transport():
    for m in (1, 2, 4, 7):
        i = np.arange(1, m+1)
        S = np.diag(.3+.15*i)+.1*np.outer(np.cos(i), np.cos(i))
        alpha = .42*np.sin(i)/sqrt(m)
        beta = sqrt(1-alpha@alpha)
        G = beta*np.eye(m)+np.outer(alpha, alpha)/beta
        for v in (-1.e-5, 1.e-5):
            A = np.linalg.det(np.eye(m)+2*v*S@G)**(-.5)
            assert abs(1-A-v*np.trace(S@G)) < 200*v*v
            step = v*1.e-3
            def amplitude(t):
                return np.linalg.det(np.eye(m)+2*t*G@S)**(-.5)
            deriv = (amplitude(v+step)-amplitude(v-step))/(2*step)
            divergence = np.trace(np.linalg.solve(np.eye(m)+2*v*G@S, 2*G@S))
            assert abs(2*deriv+A*divergence) < 1.e-6
    print("Transport derivative and first-order modulus checks passed")


def narrow():
    C = 8.
    for n in (2, 3, 6):
        for k in (100, 10000, 1000000):
            for delta in (k**(-1.25), k**(-2.), k**(-5.)):
                gain = (2/C)**2 / (pi*pi/4-(k*delta)**2)
                assert gain < .5
                # The exponential dominates fixed inverse thickness powers.
                assert (1+n/2)*log(1/delta)*sqrt(delta) < 20.
    print("Thin-gap vertical spectral inequality passed")


if __name__ == "__main__":
    cauchy()
    plateau()
    transport()
    narrow()
