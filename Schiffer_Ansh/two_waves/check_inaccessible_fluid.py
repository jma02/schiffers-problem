"""Finite checks for mixtures-with-inaccessible-fluid.md. Standard library."""
from cmath import exp
from math import pi


def phase():
    count = 0
    # Rotate the limiting direction of the small parameters to 1.
    for theta in (-1.0, 0.0, 1.0):
        tau = exp(1j*theta)
        for shift in (-pi/13, 0.0, pi/13):
            t = 0.6*tau*exp(1j*shift)
            for tilt in (-1.45, -0.5, 0.0, 0.5, 1.45):
                u = exp(1j*0.75)
                c = tau*u/t*exp(1j*tilt)
                assert (c.conjugate()*tau*u/t).real > 0
                for m in range(12, 60):
                    late = tau*2.0**(-m)*exp((-1)**m*1j/m)
                    a = -late*u/(t-late)
                    b = u/(t-late)
                    assert abs(a+t*b-u) < 1.e-12
                    assert abs(a+late*b) < 1.e-12
                    assert (c.conjugate()*a).real < 0
                    count += 1
    print(count, "late-parameter sign checks")


def hermitian():
    # J is linear in the first argument. Use J(a,a)=0,
    # J(a,h)=z, J(h,h)=-(pocket + interior).
    count = 0
    for z in (0.0, 1.0, 2+3j, 0.25-4j):
        for pocket in (0.0, 0.75):
            for interior in (0.0, 3.5):
                energy = -pocket-interior
                for t in (1.0, -1j, 0.12+0.68j, -0.32-0.45j):
                    x, y = -1/t, 1/t
                    value = (x*y.conjugate()*z + y*x.conjugate()*z.conjugate()
                             + abs(y)**2*energy)
                    assert abs(abs(t)**2*value-(energy-2*z.real)) < 1.e-12
                    assert value.real <= 1.e-12
                    count += 1
    print(count, "Hermitian energy checks")


def pocket_example():
    for j in range(4, 36):
        scale = 2.0**(-j)
        # In scaled coordinates, the arch contains the upper parabola,
        # the limiting disk covers the chord. Their loop traps (0,1/2).
        for i in range(-40, 41):
            x = i/40
            y = 2-4*x*x
            assert x*x+(y-(2-4*x*x))**2 <= 1
            assert (scale*x)**2+(1-2*scale)**2 < 1
            assert scale*(y-1) > -4*scale
        assert (0.5-2)**2 > 1 and (1+scale/2)**2 > 1
    print("32 scales checked for the pocket geometry")


if __name__ == "__main__":
    phase()
    hermitian()
    pocket_example()
