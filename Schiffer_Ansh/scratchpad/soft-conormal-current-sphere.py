"""Plane-wave current and force on the boundary of a soft sphere, using k=1."""
from math import cos, pi, sqrt

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

spec = spec_from_file_location("sphere_energy", Path(__file__).with_name("soft-inward-energy-sphere.py"))
radial = module_from_spec(spec)
spec.loader.exec_module(radial)


def legendre(degree, x):
    polynomials = [1.0, x]
    derivatives = [0.0, 1.0]
    for n in range(2, degree + 1):
        polynomials.append(((2*n-1)*x*polynomials[-1] - (n-1)*polynomials[-2])/n)
        derivatives.append(((2*n-1)*(polynomials[-2] + x*derivatives[-1])
                            - (n-1)*derivatives[-2])/n)
    return polynomials, derivatives


def quadrature(count):
    for j in range(count):
        x = cos(pi*(j + 0.75)/(count + 0.5))
        for _ in range(12):
            p, dp = legendre(count, x)
            shift = p[-1]/dp[-1]
            x -= shift
            if abs(shift) < 2e-16:
                break
        _, dp = legendre(count, x)
        yield x, 2/((1-x*x)*dp[-1]**2)


def check(a, degree=32):
    y = radial.irregular_modes(degree, a)
    far, pressure = [], []
    for ell in range(degree + 1):
        j = radial.regular_mode(ell, a)
        h = j + 1j*y[ell]
        far.append(1j*(2*ell+1)*j/h)
        pressure.append(-1j*(2*ell+1)*1j**ell/(a*a*h))
    boundary_force = radiation_force = boundary_tensor = radiation_tensor = variation = 0.0
    for x, w in quadrature(100):
        p, dp = legendre(degree, x)
        f = sum(c*t for c,t in zip(far,p))
        q = sum(c*t for c,t in zip(pressure,p))
        qx = sum(c*t for c,t in zip(pressure,dp))
        j = (q.conjugate()*qx).imag
        boundary_force += 2*pi*a*a*w*x*abs(q)**2
        radiation_force += 4*pi*w*(x-1)*abs(f)**2
        boundary_tensor += 2*pi*a*w*x*(1-x*x)*j
        radiation_tensor += 2*pi*w*(x*x-1)*abs(f)**2
        variation += 2*pi*a*w*sqrt(1-x*x)*abs(j)
    assert abs(boundary_force-radiation_force) < 1e-9*max(1,abs(radiation_force))
    assert abs(boundary_tensor-radiation_tensor) < 1e-9*max(1,abs(radiation_tensor))
    assert radiation_tensor < 0 and variation > 2*abs(radiation_tensor)
    print(f"ka={a:.4f} force={boundary_force:.9g} Tzz={boundary_tensor:.9g} "
          f"Txx={-radiation_tensor/2:.9g} variation/bound={variation/(-2*radiation_tensor):.6g}")


if __name__ == "__main__":
    for radius in [0.25, 1.0, 2.0, pi, 6.3]:
        check(radius)
