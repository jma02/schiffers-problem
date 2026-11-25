"""A hard-wall point-normal probe from a plane wave and an outgoing dipole."""

from cmath import exp
from math import cos, pi, sin

from experiment import j, scattering, y


def legendre_derivatives(t, cutoff):
    p, q, dp, dq = 1.0, t, 0.0, 1.0
    yield dp
    for n in range(1, cutoff + 1):
        yield dq
        p, q, dp, dq = q, ((2 * n + 1) * t * q - n * p) / (n + 1), dq, (
            (2 * n + 1) * (q + t * dq) - n * dp) / (n + 1)


def plane_normal(dx, dz, cutoff, r=3.4):
    value = 1j * exp(1j * r * dz)
    for n, dp in enumerate(legendre_derivatives(dz, cutoff)):
        h = complex(j(n, r), y(n, r))
        value += (2 * n + 1) * 1j**n * scattering("Neumann", n, 2) * h * dp / r
    return dx * value


def dipole_scaled(dx, dz, radius, cutoff, r=3.4):
    # 4*pi*R*exp(-iR) times the dipole total wave at direction -d.
    # hp,hc are the scaled outgoing Hankel functions, evaluated at finite R.
    hp, hc = -1j, -1 - 1j / radius
    value = 0j
    for n, dp in enumerate(legendre_derivatives(-dz, cutoff)):
        if n == 0:
            hn = hp
        else:
            hn = hc
            hp, hc = hc, (2 * n + 1) * hc / radius - hp
        h = complex(j(n, r), y(n, r))
        radial = j(n, r) + scattering("Neumann", n, 2) * h
        value += 1j * (2 * n + 1) * hn * radial * (-dx) * dp / r
    return value


def orientation_control(theta, phi):
    # Reciprocal toy with a finite set of exceptional second directions.
    # The shape axes are rotated by phi about the prescribed first incidence.
    dot = cos(theta)**2 + sin(theta)**2 * cos(phi)
    return sin(theta)**2 * (1 - dot**2)


if __name__ == "__main__":
    dx, dz = .8, .6
    plane = plane_normal(dx, dz, 22)
    assert abs(plane - plane_normal(dx, dz, 16)) < 1e-10
    assert all(plane_normal(0., cos(pi * i / 37), 16) == 0 for i in range(38))
    print(f"Hard sphere: whole yz incidence circle passes the normal test; "
          f"off-circle |d_x u|={abs(plane):.9f}")
    errors = []
    for radius in (100., 1000., 10000.):
        dipole = dipole_scaled(dx, dz, radius, 22)
        errors.append(abs(dipole - plane))
        print(f"  R={radius:6.0f}  4*pi*R*exp(-iR)*dipole={dipole:.8f}  error={errors[-1]:.3e}")
    assert abs(plane) > .2 and errors[2] < .12 * errors[1] < .015 * errors[0]
    theta = pi / 3
    assert abs(orientation_control(theta, 0)) < 1e-14
    ratios = [orientation_control(theta, phi) / phi**2 for phi in (.05, .01, .002)]
    print(f"Prescribed-pair toy: rotated gap factor / phi^2 = {[round(v, 7) for v in ratios]}")
    assert abs(ratios[-1] - sin(theta)**4) < 1e-6
