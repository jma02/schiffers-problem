"""Numerical checks for unequal-spacing-and-capacities-at-the-critical-circle.md.

Standard library. These check the kernel estimates, not the PDE theorem.
"""
from cmath import exp
from math import pi, tanh, sin, cos


def paired(u, b, e, k):
    # h=1 after division by h
    return sum(2*u/(u*u-((e+1j*b)*(j+.5))**2) for j in range(k))


def sums():
    for u in (0., 1e-6, -.5, 1., -19., 123.):
        for b in (.75, 3., 32.):
            for k in (7, 57, 4096):
                v = paired(u, b, 0., k)
                exact = pi/b*tanh(pi*u/b)
                assert abs(v-exact) <= 2*abs(u)/(b*b*k)+1e-12
                for e in (.01, -.05, .09):
                    assert abs(paired(u, b, e, k)-v) <= 5*abs(e)/b**2
    print("Paired slopes and hyperbolic tangent tails checked")


def shifts():
    n = 170
    for a in ([sin(i*2*pi/n) for i in range(n)],
              [int(i > n//3) for i in range(n)],
              [i % 2 for i in range(n)]):
        tv = sum(abs(a[i]-a[i-1]) for i in range(n))
        for k in (1, 5, 20, 40):
            mean = sum(abs(a[(i+j)%n]-a[i])/abs(j)
                       for i in range(n) for j in range(-k, k+1) if j)/n
            assert mean <= 2*tv*k/n + 1e-10
            if tv == n:
                assert mean >= 2
    print("Mean variation checked for smooth, jumping and alternating data")


def uneven(n):
    # Smooth unequal angles, heights and weights, with a jump away
    # from the midpoint being tested. Compare the kernel at two radii
    # a bounded number of mesh widths apart.
    h = 1/n
    i = n//4
    def theta(j):
        return 2*pi*h*j+.4*sin(2*pi*h*j)
    def radius(j):
        return 3+n**(-.6)*cos(2*pi*h*j)
    def amp(j):
        return 2+.4*cos(4*pi*h*j)+.3*(j > n//2)
    phi = (theta(i)+theta(i+1))/2
    weights = [amp(j) for j in range(n)]
    nodes = [radius(j)*exp(1j*(theta(j)-phi)) for j in range(n)]
    a = (radius(i)+radius(i+1))/2
    b = radius(i)*(theta(i+1)-theta(i))/h
    def kernel(t):
        return h*sum(m/(a+t*h-z) for m, z in zip(weights, nodes))/(2*pi)
    err = 0.
    for t in (-15., -1., 0., 2., 18.):
        exact = kernel(t)-kernel(-30.)
        target = amp(i)/(2*b)*(tanh(pi*t/b)-tanh(-30*pi/b))
        err = max(err, abs(exact-target))
    return err


if __name__ == "__main__":
    sums()
    shifts()
    errors = [uneven(n) for n in [256, 1024, 4096, 16384, 65536]]
    assert all(b < a for a, b in zip(errors, errors[1:]))
    assert errors[-1] < .001
    print("Nonuniform row errors:", errors)
