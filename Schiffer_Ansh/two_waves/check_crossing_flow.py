"""Deterministic checks for the two-field crossing argument (standard library)."""
from cmath import exp
from itertools import product
from math import cos, sin, pi, sqrt


def det(a, b):
    return a[0]*b[1] - a[1]*b[0]


def check_minor():
    A = (1.0, -2.0)
    B = (1+3j, 2-1j)
    V = (1.5, 2.0)
    for lam in (0.42, 0.76, 0.92):
        U = [a/2 for a in A]
        D = [(a-b/lam)/2 for a, b in zip(A, B)]
        H = det(U, D)
        alpha = det(V, B)/det(A, B)
        beta = det(A, V)/det(A, B)
        assert abs(det(V, D)/H - 2*(alpha+lam*beta)) < 1e-13
        for error in (0, 3+2j, -2j, -0.2+0.8j):
            col = [lam*b/2+error*v for b, v in zip(B, V)]
            dI = det(col, D)/H
            assert abs(dI - (lam**2+2*error*(alpha+lam*beta))) < 1e-13
    print("Frozen determinant and complex perturbations passed")


def check_divergence():
    # Helmholtz solution and a nonconstant complex coefficient.
    def values(x, y):
        u = cos(0.6*x+0.8*y)
        s = -sin(0.6*x+0.8*y)
        b = 1+2j+(3-1j)*y
        db = 3-1j
        uz = (0.6-0.8j)*s/2
        F = (b*uz).conjugate()
        predicted = -b.real*u/2+(db*uz).conjugate().imag
        return F, predicted

    h = 1e-5
    for x, y in product((-0.5, 0.1, 2.0), (0.0, 0.35, 4.0)):
        vx = (values(x+h, y)[0]-values(x-h, y)[0]).real
        vy = (values(x, y+h)[0]-values(x, y-h)[0]).imag
        assert abs((vx+vy)/(2*h)-values(x, y)[1]) < 1e-8
    print("Divergence with mixed derivatives canceled")


def check_cone():
    eps = 1e-4
    gamma = 0.75
    # Lower bound -4 eps / |w| and 1/(9 r) for the near part give C1=36.
    assert 36*eps*2**gamma/(1-2**(gamma-1)) < 0.5
    for j, a in product(range(-10, 22), range(513)):
        radius = 2.0**j
        w = radius*exp(2j*pi*a/512)
        if w.real < -eps*radius:
            continue
        kernel = (w+2).real / abs(w+2)**2
        assert kernel >= -4*eps/radius
        if radius <= 1:
            assert kernel >= 1/9 - 1e-14
    print("Cone kernel and dyadic absorption passed")


def check_paths():
    # Piecewise constant path data, including nearly stationary pieces.
    for shift in range(5):
        dt = 1e-6
        E = cost = arc = error = 0.0
        for j in range(1, 401):
            v = (1+sin(j+shift))*exp(1j*j) if j % 3 else 1e-12
            g = 5*abs(sin(0.3*j+shift))
            c = 1+exp(1j*j)/8
            main = c*v.conjugate()*v
            assert main.real-0.25*abs(main.imag) >= 0.75*abs(v)**2-1e-15
            E += dt*abs(v)**2
            cost += dt*(1+g*g)
            arc += dt*(1+g)*abs(v)
            error += dt*sqrt(E*cost)*(1+g)*abs(v)
            assert arc <= sqrt(2*E*cost)+1e-15
            assert error <= sqrt(2)*E*cost+1e-15
    print("Integrated error relative to squared speed passed")


if __name__ == "__main__":
    check_minor()
    check_divergence()
    check_cone()
    check_paths()
