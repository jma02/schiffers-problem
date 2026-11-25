"""Test the all-dimensional soft shell estimate on physical plane-wave spheres.

The axisymmetric 3D field has only an r-theta component of its two-form.
Angular and radial quadratures give illustrative values, not certified intervals.
"""
from importlib.util import module_from_spec, spec_from_file_location
from math import pi
from pathlib import Path
import numpy as np


def import_radial():
    path = Path(__file__).with_name("soft-inward-energy-sphere.py")
    spec = spec_from_file_location("radial_sphere", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


radial = import_radial()


def trial(a, b, degree, radial_count, angular_count):
    # k=1. The true outer sphere is a; test an arbitrary rival containing B_b.
    theta_nodes, theta_weights = np.polynomial.legendre.leggauss(angular_count)
    theta = pi*(theta_nodes+1)/2
    x, st = np.cos(theta), np.sin(theta)
    weights = pi/2*theta_weights*st
    poles = radial.irregular_modes(degree+1, a)
    n = np.arange(degree+1)
    j_a = np.array([radial.regular_mode(i, a) for i in n])
    ratios = j_a/(j_a+1j*np.array(poles[:degree+1]))
    partial = (2*n+1)*1j**n
    polynomials = np.polynomial.legendre.legvander(x, degree).T
    derivatives = np.zeros_like(polynomials)
    second = np.zeros_like(polynomials)
    for i in range(1, degree+1):
        derivatives[i] = i*(polynomials[i-1]-x*polynomials[i])/(1-x*x)
        second[i] = (2*x*derivatives[i]-i*(i+1)*polynomials[i])/(1-x*x)
    far = (1j*(2*n+1)*ratios) @ polynomials
    eigenvalue = 2*pi*np.dot(weights, (1-x*x)*abs(far)**2)
    debit = 4*eigenvalue
    nodes, radial_weights = np.polynomial.legendre.leggauss(radial_count)
    budgets = np.zeros(4)
    for node, rw in zip(nodes, radial_weights):
        r = (a+b+(a-b)*node)/2
        regular = np.array([radial.regular_mode(i, r) for i in range(degree+2)])
        irregular = np.array(radial.irregular_modes(degree+1, r))
        outgoing = regular+1j*irregular
        value = partial*(regular[:-1]-ratios*outgoing[:-1])
        derivative = n/r*value-partial*(regular[1:]-ratios*outgoing[1:])
        d2 = -2/r*derivative + (n*(n+1)/r**2-1)*value
        ur = derivative @ polynomials
        ux = value @ derivatives
        ut = -st/r*ux
        hrr = d2 @ polynomials
        hrt = -st/r*(derivative @ derivatives-ux/r)
        htt = ur/r+((1-x*x)*(value @ second)-x*ux)/r**2
        hpp = ur/r-x*ux/r**2
        form = (ur.conj()*ut).imag
        lap = -2*form + 2*(hrr.conj()*hrt+hrt.conj()*htt).imag
        orientation_cost = abs(form)/(r*st)**2
        scalar = -np.sign(form)*lap
        # Where form is zero the a.e. formula is enough for volume integrals.
        entries = [
            2*abs(form)+abs(hrr)**2+2*abs(hrt)**2+abs(htt)**2+abs(hpp)**2,
            abs(lap),
            np.maximum(scalar,0),
            np.maximum(scalar-orientation_cost,0),
        ]
        budgets += np.array([weights @ e for e in entries])*rw*pi*(a-b)*r**2
    return budgets/debit


if __name__ == "__main__":
    for outer, inner in [(1,.9),(2,1.8),(2,1.5),(np.pi,2.8),(4,3.5),(6,5.5)]:
        coarse = trial(outer, inner, 23, 14, 60)
        refined = trial(outer, inner, 32, 28, 130)
        assert np.all(np.diff(refined) < 1e-10)
        assert abs(coarse[0]-refined[0]) < 2e-5*max(1, refined[0])
        print(f"ka={outer:.4f} kb={inner:.4f}  Hessian, Laplacian, signed, orientation "
              + " ".join(f"{v:.6f}" for v in refined)
              + f"   last change {abs(coarse[-1]-refined[-1]):.3g}")
