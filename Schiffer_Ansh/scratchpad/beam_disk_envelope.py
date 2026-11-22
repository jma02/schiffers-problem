"""Interval check for the fixed finite receiver beam on an entire inner disk.

Run with python-flint. The optional argument is a directory containing flint.
"""

import sys

if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])

from flint import acb, arb, ctx


ctx.prec = 128
pi = arb.pi()
k = 16
radius = arb(".8")
center = acb(arb(".10"), arb("-.57"))


def cis(t):
    return acb(0, t).exp()


def outer(t):
    z = 2 * cis(t)
    n = z
    for j, (amplitude, phase) in enumerate(
        [(".32", ".22"), (".16", ".85"), (".045", "-.41")], 1
    ):
        term = arb(amplitude) * cis(arb(phase) - j * t)
        z += term
        n -= j * term
    return z, n


def pressure_bound():
    # A^2 and J in the star-shaped scattered-field multiplier identity.
    count = 4096
    a2, j0 = arb(0), arb(0)
    for j in range(count):
        t = arb((2*j+1)*pi/count, (pi/count).upper())
        z, n = outer(t)
        x = z-center
        hds = (x*n.conjugate()).real
        assert hds > 0
        a2 += (arb(1)/4+k*k*(abs(x)-x.real)**2)*abs(n)**2/hds
        j0 += n.real*(x.real-abs(x))
    a2 *= 2*pi/count
    j0 *= 2*pi/count
    return a2.sqrt()+(a2-2*k*k*j0).sqrt()


def disk_envelope():
    radial_steps, angular_count = 64, 512
    dr = radius/radial_steps
    dt = 2*pi/angular_count
    focus = outer(arb("2.12"))[0]
    omega = [cis(2*pi*i/96) for i in range(96)]
    raw = [(36*(w.real-1)).exp() for w in omega]
    normalizer = sum(raw)
    weights = [w/normalizer for w in raw]
    diff = [w-1 for w in omega]
    m2 = sum(2*w*(1-o.real) for w, o in zip(weights, omega))
    # Multiplication by exp(ik d.(x-focus)) preserves the physical modulus.
    start = [w*cis(-k*((center-focus)*b.conjugate()).real)
             for w, b in zip(weights, diff)]
    maximum_squared = arb(0)
    for j in range(angular_count):
        direction = cis(j*dt)
        step = [cis(-k*dr*(direction*b.conjugate()).real) for b in diff]
        values = start[:]
        for r in range(radial_steps+1):
            total = sum(values)
            upper = (abs(total)**2).upper()
            if upper > maximum_squared:
                maximum_squared = upper
            if r != radial_steps:
                values = [a*b for a, b in zip(values, step)]
    # Tensor-product piecewise linear interpolation of the complex demodulated
    # amplitude: each positive interpolation rule has sup norm one.
    angular_second = k*radius*m2.sqrt()+k*k*radius**2*m2
    grid_correction = (k*k*m2*dr**2 + angular_second*dt**2)/8
    print("Grid maximum upper and radial/angular interpolation allowance",
          maximum_squared.sqrt(), grid_correction)
    return maximum_squared.sqrt()+grid_correction


if __name__ == "__main__":
    pressure = pressure_bound().upper()
    envelope = disk_envelope().upper()
    print("Outer pressure sqrt upper, whole disk beam upper", pressure, envelope)
    assert pressure < 180 and envelope < arb(".029")
    star = pressure*envelope*(2*pi).sqrt()*radius/arb(".44")
    convex = pressure*envelope*(2*pi*radius/arb(".25")).sqrt()
    print("Collision bounds for star-shaped and convex families", star, convex)
    assert star < 24 and convex < 24
