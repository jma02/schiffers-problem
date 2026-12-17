"""Checks for the physical field at a tangency. Standard library only."""
from math import sqrt, hypot, isclose


def stationary():
    for kap in (.05, .4, 1., 7., 20.):
        w = sqrt(2/(3*kap))
        derivative = -.5/w**2 + kap/2 + 3*kap**2*w*w/8
        second = 1/w**3 + 3*kap**2*w/4
        assert abs(derivative) < 2e-14
        assert isclose(kap*sqrt(w/second), 1/sqrt(3), rel_tol=1e-13)
    print("Stationary coefficient agrees with 1/sqrt(3)")


def graph(h, u):
    # Top of the unit circle centered at (0,-1), after scaling.
    c = sqrt(1-(h*u)**2)
    return -u**2/(1+c), -u/c


def phase():
    counts = [0, 0, 0, 0]
    for h in (1e-3, 1e-5, 1e-7):
        for s in (-1., 0., 1.):
            t = .7 - s*s/2
            for j, shells in enumerate(((3*h, .01, .04), (-h, 0., h),
                                        (-.05/h, -1., -5*h), (30., .05/h))):
                for z in shells:
                    f, fp = graph(h, s-z)
                    b = t-f
                    R = hypot(z, h*b)
                    derivative = ((z/R-1)/h**2 if z < 0 else -b*b/(R*(R+z))) + b*fp/R
                    dz = 1e-5*max(h, abs(z))

                    def raw(q):
                        # Derivative of the unscaled physical phase by differences.
                        local = t - graph(h, s-q)[0]
                        distance = hypot(h*q, h*h*local)
                        if q >= 0:
                            return h*local*local/(distance+h*q)
                        return (distance-h*q)/h**3

                    measured = (raw(z+dz)-raw(z-dz))/(2*dz)
                    assert isclose(derivative, measured, rel_tol=2e-7)
                    size = (1/z**2 if j == 0 else z*z if j == 3 else 1/h**2)
                    assert .01 < abs(derivative)/size < 4
                    assert (derivative > 0) == (j == 3)
                    counts[j] += 1
    print("Phase derivative tests, small positive / central / negative / large", counts)


if __name__ == "__main__":
    stationary()
    phase()
