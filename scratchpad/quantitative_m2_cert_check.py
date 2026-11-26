"""Independent SciPy diagnostics for the exact trace certificate.

The proof is quantitative_m2_cert.py; these floating-point checks compare
against exact disk solutions and exercise cases that must fail certification.
Run: .venv/bin/python -I scratchpad/quantitative_m2_cert_check.py
"""

from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np
from scipy.special import h1vp, hankel1, jv, jvp, yv

sys.path.insert(0, str(Path(__file__).resolve().parent))
from quantitative_m2_cert import certify, enclose_bound, verify_spectral_radius  # noqa: E402
from disk_exterior import K, hankel_box  # noqa: E402


def main():
    cert = certify()
    x, lam, P = (float(cert[key]) for key in ("x", "lam", "P"))
    for point in (cert["x"], cert["P"]):
        ji, yi = hankel_box(point, point)
        for n in range(K+1):
            for interval, value in ((ji[n], jv(n, float(point))),
                                    (yi[n], yv(n, float(point)))):
                # SciPy itself is floating point; tolerate its rounding error.
                tolerance = 2e-13*max(1, abs(value))
                assert float(interval.lo)-tolerance <= value <= float(interval.hi)+tolerance
    print("Bessel enclosures agree with independent SciPy evaluations.")

    n = np.arange(41)
    weights = np.where(n == 0, 1., 2.)
    H = hankel1(n, x)
    J = jv(n, x)
    # Compute b from derivatives, independently of the certificate's quotient.
    b = -x*np.real(h1vp(n, x)/H) + lam*2/(np.pi*abs(H)**2) + x*jvp(n, x)/J
    q = J/(lam*J-yv(n, x))
    assert np.all(b > 0)
    assert np.allclose(b, 2/(np.pi*abs(H)**2*q), rtol=3e-13)
    M = abs(hankel1(n, P))
    totals = [np.sum(weights*q*M**j) for j in range(3)]
    direct_bound = np.sqrt(1+lam**2)/2*(np.sqrt(totals[0]*totals[2])+totals[1])
    assert direct_bound < float(cert["bound"]) < 1
    assert float(cert["bound"])-direct_bound < 2e-7
    print(f"Independent 41-mode bound: {direct_bound:.12f}; rational upper bound: {float(cert['bound']):.12f}.")

    # Incidence along angle zero.  Empty obstacle saturates the trace ball;
    # nonempty centered soft disks must lie inside it.
    phases = (1j)**n
    center = phases*(lam-1j)/(np.pi*H*b)
    radius_squared = (1+lam**2)*totals[0]
    theta = np.linspace(0, 2*np.pi, 721)
    worst_ratio = 0.
    for a in (0., .05, .3, .6, .9):
        beta = np.zeros(len(n), complex) if a == 0 else -phases*jv(n, a)/hankel1(n, a)
        trace = phases*J + beta*H
        distance_squared = np.sum(weights*2*np.pi*b*abs(trace-center)**2)
        if a == 0:
            assert abs(distance_squared/radius_squared-1) < 3e-13
        else:
            assert distance_squared < radius_squared
        worst_ratio = max(worst_ratio, distance_squared/radius_squared)
        for r in (P, 2*P, 5*P):
            scattered = (weights*beta*hankel1(n, r)) @ np.cos(np.outer(n, theta))
            assert np.max(abs(scattered)) < float(cert["bound"])
    print(f"Exact disk solutions satisfy the trace-ball and radiation bounds (largest squared-radius ratio {worst_ratio:.12f}).")

    # Negative controls: the inequality, positivity, and spectral-radius
    # tests are independent requirements, and must not silently pass.
    assert enclose_bound(x=F(37, 40))["bound"] > 1
    try:
        enclose_bound(lam=0)
    except AssertionError as error:
        assert "nonpositive trace weight" in str(error)
    else:
        raise AssertionError("accepted a nonpositive trace weight")
    try:
        verify_spectral_radius(F(39, 10))
    except AssertionError as error:
        assert "could not prove" in str(error)
    else:
        raise AssertionError("accepted a radius beyond the first J1 zero")
    print("Negative controls passed: x=0.925, lambda=0, and P=3.9 are not certified.")


if __name__ == "__main__":
    main()
