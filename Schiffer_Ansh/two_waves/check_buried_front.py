"""Upper-line and front-wall checks. Standard library only."""
from math import cos, sin, sqrt
from cmath import exp


def upper_line():
    count = 0
    for k in (12., 120., 740.):
        for H in (2., 3.25, 6.75):
            for xi in (-.07, -.03, 0., .08):
                rate = k*sqrt(1-xi**2)
                for sign in (-1., 1.):
                    field = exp(1j*sign*rate*H)
                    derivative = 1j*sign*rate*field
                    value = field*cos(rate*H)-derivative*sin(rate*H)/rate
                    assert abs(value-1.) < 2.e-14
                    count += 1
    print("Incoming and outgoing plane transfers:", count)


def branches():
    # A real analytic asymmetric support function. Normal and tangent
    # components are respectively (sin z,-cos z) and (cos z,sin z).
    def support(z):
        return 1+.12*cos(2*z)+.035*sin(3*z)

    def radius(z):
        return 1-.36*cos(2*z)-.28*sin(3*z)

    def point(z, factor):
        beta, alpha = cos(z), sin(z)
        s = support(z)
        ds = -.24*sin(2*z)+.105*cos(3*z)
        v = -factor*beta*radius(z)
        return (s*alpha+ds*beta+v*sin(2*z),
                -s*beta+ds*alpha-v*cos(2*z))

    count = 0
    eps = 1.e-5
    for j in range(-50, 51):
        z = j/5000.
        beta, alpha = cos(z), sin(z)
        for f in (.5, 1.):
            a, b = point(z-eps, f), point(z+eps, f)
            dx, dy = ((b[i]-a[i])/(2*eps) for i in range(2))
            def cumulative(y):
                return -f*cos(y)**3*radius(y)
            dn = (cumulative(z+eps)-cumulative(z-eps))/(2*eps*beta)
            assert abs(dx*alpha-dy*beta-dn) < 1.e-8
            assert abs(dx*cos(2*z)+dy*sin(2*z)
                       - beta*radius(z)*(1-2*f)) < 1.e-8
            if f == .5:
                assert abs(dx) < .03*abs(dy)
            else:
                assert dx < -.5
            count += 1
    print("Focus and second equal-modulus branch identities:", count)


def wall():
    # Test nonsmooth concentration in the Taylor bound (4) by using
    # unit jumps of slope. The kernel bound is linear in the variation.
    count = 0
    for k in (12., 256., 1024.):
        for h in (-.5, -.1, -.02, .01, .2):
            for z in (-.4, -.01, -.001, .003, .05, .8):
                remainder = max(0., z-h)-max(0., -h)-z*(h < 0.)
                val = k*abs(remainder)/(1+k*abs(z))**4
                assert val <= (1+k*abs(h))**-3 + 1.e-15
                count += 1
        # At bounded curvature the same individual error is at most O(1/k).
        vals = [k*(j/k)**2/(1+j)**4 for j in range(101)]
        assert max(vals) <= 1/(16*k)+1.e-15
    print("Tangent remainder checks:", count)


if __name__ == "__main__":
    upper_line()
    branches()
    wall()
