"""Newton potential of the slow-phase density for a 3D soft plane-wave sphere."""
from importlib.util import module_from_spec, spec_from_file_location
from math import pi
from pathlib import Path
import numpy as np


def load_radial():
    spec = spec_from_file_location("radial", Path(__file__).with_name("soft-inward-energy-sphere.py"))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def standing_control():
    a, r_max = pi, 2*pi
    for pole in (0, a/2, a, (a+r_max)/2, r_max, 3*pi):
        breaks = [a] + ([pole] if a < pole < r_max else []) + [r_max]
        potential = 0.
        for lo, hi in zip(breaks, breaks[1:]):
            x, w = np.polynomial.legendre.leggauss(24)
            r = (hi+lo+(hi-lo)*x)/2
            potential += (hi-lo)/2*np.dot(w, r*abs(np.sin(r))/np.maximum(r,pole))
        modulus = abs(np.sin(pole)/pole) if a<pole<r_max else 0.
        reference = modulus + a/max(pole,a) + r_max/max(pole,r_max)
        assert abs(potential-reference)<1e-12, (pole,potential,reference)
    print("Radial standing-wave control: six Newton potentials agree within 1e-12.")


def test_mask(a, outer, modes=30, angular_count=140, radial_count=40):
    radial = load_radial()
    n = np.arange(modes+1)
    ja = np.array([radial.regular_mode(i,a) for i in n])
    y_a = np.array(radial.irregular_modes(modes,a))
    ratio = ja/(ja+1j*y_a)
    plane = (2*n+1)*1j**n
    nodes, ww = np.polynomial.legendre.leggauss(angular_count)
    theta = pi*(nodes+1)/2
    x, st = np.cos(theta), np.sin(theta)
    wt = pi/2*ww*st
    polynomials = np.polynomial.legendre.legvander(x,modes).T
    dx = np.zeros_like(polynomials)
    for i in range(1,modes+1):
        dx[i] = i*(polynomials[i-1]-x*polynomials[i])/(1-x*x)
    poles = np.array([-.95*a,0,.95*a])
    potential = np.zeros(len(poles))
    mass = 0.
    nodes, weights = np.polynomial.legendre.leggauss(radial_count)
    for node, weight in zip(nodes,weights):
        r = (outer+a+(outer-a)*node)/2
        reg = np.array([radial.regular_mode(i,r) for i in range(modes+2)])
        out = reg+1j*np.array(radial.irregular_modes(modes+1,r))
        mode = plane*(reg[:-1]-ratio*out[:-1])
        mode_r = n/r*mode-plane*(reg[1:]-ratio*out[1:])
        U = mode @ polynomials
        Ur = mode_r @ polynomials
        Ut = -st/r*(mode @ dx)
        rho = abs(U)
        Jr, Jt = (U.conj()*Ur).imag, (U.conj()*Ut).imag
        source = np.maximum(rho - (Jr**2+Jt**2)/np.maximum(rho,1e-100)**3,0)
        volume = pi*(outer-a)*weight*r*r
        mass += volume*(wt@source)
        for i,pole in enumerate(poles):
            dist = np.sqrt(r*r+pole*pole-2*r*pole*x)
            potential[i] += volume*(wt @ (source/dist))/(4*pi)
    return mass/(8*pi*a),potential


if __name__ == "__main__":
    standing_control()
    for a,outer in [(1,1.5),(1,3),(2,3),(2,4),(4,6),(6,9)]:
        low, p1 = test_mask(a,outer,24,80,24)
        mass, p2 = test_mask(a,outer)
        delta = max(abs(mass-low),max(abs(p2-p1)))
        assert delta < .004*max(1,mass)
        print(f"a={a:g}, R={outer:g} mass/(8*pi*a)={mass:.7f}, "
              f"three pole potentials {p2[0]:.7f}, {p2[1]:.7f}, {p2[2]:.7f}; refinement {delta:.2g}")
