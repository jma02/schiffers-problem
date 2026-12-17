"""Algebra and examples for a partial analytic boundary. Not a PDE proof."""
from cmath import exp, log, pi, sqrt
from math import cos, sin, exp as real_exp
import sympy as sy


def check_examples():
    # Circle translated so its center is not a point on the arc.
    c = 1.5 + 0.2j
    r = 1.75
    for j in range(57):
        z = c + r * exp(2j * pi * j / 57)
        assert abs(c.conjugate() + r**2 / (z - c) - z.conjugate()) < 2e-14
    # Joukowski parameter. The square root on the desired branch is
    # ((a+b) w - (a-b)/w)/2, including the left half of the ellipse.
    a, b, w = sy.symbols("a b w", positive=True)
    z = ((a + b)*w + (a - b)/w)/2
    q = ((a + b)*w - (a - b)/w)/2
    assert sy.cancel(z**2 - q**2 - (a**2-b**2)) == 0
    reflected = ((a*a + b*b)*z - 2*a*b*q)/(a*a-b*b)
    assert sy.cancel(reflected - z.subs(w, 1/w)) == 0
    assert sy.cancel(sy.limit(reflected/z, w, sy.oo)-(a-b)/(a+b)) == 0


def check_contact():
    # X=A(t), Y=B(u), c=leading(A)/leading(B).
    x, y, a, b, p, q, k, d = sy.symbols("x y a b p q k d", nonzero=True)
    X, Y = a/x + p, b/y + q
    ratio = a*Y/(b*X)
    assert sy.cancel(ratio*y/x-1-(a*q*y-b*p*x)/(b*(a+p*x))) == 0
    alpha, beta = sy.I*k/(2*d), sy.I*k*d/2
    assert sy.simplify(alpha*beta + k**2/4) == 0
    assert sy.simplify((-k**2*Y/(4*X))/alpha**2 - d**2*Y/X) == 0
    # Fixed local primitive in the example g(z)=-log|z|+Re(z+0.2z^2).
    # A branch shift may be very large. The exponential cancels it.
    for h in (9, 27, 55, 100):
        x0 = exp(-h + .3j)
        y0 = x0 * (1 + (.8+.2j)*real_exp(-h/20))
        f = lambda z: z+.2*z*z
        for n in (-75, 0, 57):
            angle = .35
            F = log(x0) - log(y0) + f(y0)-f(x0) + 1j*(angle+2*pi*n)
            assert abs(exp(-F+1j*angle)-y0/x0*exp(f(x0)-f(y0))) < 2e-13
            assert abs(1-exp(-F+1j*angle)) < 1.1*real_exp(-h/20)
    for j in range(51):
        theta = j * 2*pi/51
        F = .8 + .7*cos(theta) + 1j * sin(theta)
        assert abs(log(1-exp(-F+.35j)).imag) < pi/2


def check_last_path():
    alpha = 1.7j*exp(-.7j)
    beta = 1.7j*exp(.7j)
    for radius in (40, 120, 400):
        # Finite horizontal limit, signed vertical incidence grows.
        Y = radius * beta.conjugate() / abs(beta)
        X = .4j + 1/Y
        assert (alpha*X+beta*Y).real > 1.6*radius
        # Two simple poles. Solve (sY+b)Y=radius^2 explicitly.
        for s in (.4, -.35j, 1.7+.5j):
            b = .7-.3j
            Y = (-b+sqrt(b*b+4*s*radius**2))/(2*s)
            X = s*Y+b
            assert abs(X*Y/radius**2-1) < 2e-14
            assert .25 < abs(X/Y) < 2.0
            phase = (alpha*X+beta*Y) / radius
            assert abs(abs(exp(phase))*abs(exp(-phase))-1) < 3e-14


if __name__ == "__main__":
    check_examples()
    check_contact()
    check_last_path()
    print("Partial reflection: circle, ellipse, pole ratios, phase and last paths passed.")
