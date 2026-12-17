"""Checks for the spectral pattern test. Uses only the Python standard library."""
from cmath import exp
from math import cos, sin, pi, sqrt


def incident_test():
    # Reversing the second frequency conjugates its coefficient only
    # for the real incident part. No far-field reversal is assumed.
    count = 0
    for theta in (0, 1e-7, 0.25, 1.8, pi-1e-7, pi):
        a, b = cos(theta), sin(theta)
        for x, y in ((2.3, -0.41), (-1, 0.12), (0, 2)):
            z1, z2 = 1-3j, -2+4j
            u = z1*exp(1j*x)+z2*exp(1j*(a*x+b*y))
            dx, dy, z = (a, b, z2) if a >= 0 else (-a, -b, z2.conjugate())
            s = ((dx-1)*x+dy*y)/2
            t = x+s
            A = z1+z
            val = exp(1j*t)*(A*cos(s)+1j*(z-z1)*sin(s))
            assert abs(val.real-u.real) < 1e-12
            count += 1
    for tau in (1e-4, 1e-6, 1e-8):
        assert abs(sin(2*tau)/tau-2) <= 2*tau**2+1e-15
    print(count, "real frequency reductions and divided differences passed")


def radiation_test():
    # Dimension three, w=e^(ir)/r. H is the sphere integral with density
    # i^(-1)/(2*pi), which has incoming coefficient one.
    g = -1j/(2*pi)
    assert abs((2*pi)*1j*g-1) < 1e-14
    assert abs(-(2*pi)*1j*g+1) < 1e-14
    for r in (0.4, 1.7, 3.0, 4.9):
        H = 4*pi*g*sin(r)/r
        w = exp(1j*r)/r
        assert abs(w.real-H/2-w) < 1e-13
    print("Incoming subtraction and outgoing sign passed")


def energy_test():
    # u solves the Dirichlet equation on the two intervals outside [-a,a].
    # Inside the obstacle the zero extension still contributes to u-P.
    a, R = 0.53, 4.0
    v = sin(R-a)-cos(R)
    dv = cos(R-a)+sin(R)
    # Q(u-P) = exterior-sphere expression for this one-dimensional model.
    boundary = 2*(cos(R)*dv+v*dv+v*sin(R))
    # Integrate directly by primitives on the material and the exterior.
    integral = -sin(2*a) + 2*(v*dv + cos(a)*(1+sin(a)))
    assert abs(integral-boundary) < 1e-12
    print("Real boundary energy including the zero extension passed")


if __name__ == "__main__":
    incident_test()
    radiation_test()
    energy_test()
