"""Exact algebra and a circular boundary check for the affine flux proof.

Requires SymPy. The exponent examples are not scattering constructions.
"""
from math import cos, exp, pi, sin
from sympy import (I, Matrix, Rational, factor, im,
                   simplify, symbols, zeros)


def scalar():
    x, y, p, q, k, c = symbols("x y p q k c")
    mu = Matrix([p, q])
    # Formal differential variables. The constrained gradient has symbol
    # xi-mu. Mixed derivatives commute. Its shifted divergence gives L.
    xi = Matrix([x, y])
    lam = k*k+mu.dot(mu)
    L = (xi+mu).dot(xi-mu)
    assert factor(L+lam) == x*x+y*y+k*k
    assert simplify((x-I*c)*L-((p-I*c)*L-lam*(x-p))
                    - (x-p)*(x*x+y*y+k*k)) == 0
    # Evaluate the normal derivative formula at a unit normal.
    nu = Matrix([Rational(3, 5), Rational(4, 5)])
    e = Matrix([1, 0])
    A = p-I*c
    assert simplify((mu-lam/A*e).dot(nu)*A
                    - A*mu.dot(nu)+lam*e.dot(nu)) == 0
    print("scalar equation and outgoing trace symbol checked")


def conormal():
    # Integrate a signed current on the unit circle independently of
    # the volume calculation. Take e=(1,0), k=1, c=3/5.
    for x in (-1, 0, 1):
        ell = Matrix([x, I/2])
        lam = 1+ell.dot(ell)
        q = ell-lam/(x-3*I/5)*Matrix([1, 0])
        u, v = float(im(q[0])), float(im(q[1]))
        if x:
            assert (x*u > 0) == (x < 0)
        n = 2400
        boundary = volume = 0.
        for j in range(n):
            t = (2*j+1)*pi/n
            boundary += exp(2*x*cos(t))*(u*cos(t)+v*sin(t))*2*pi/n
            # Vertical sections of the disk with horizontal variable cos(t).
            if t < pi:
                volume += exp(2*x*cos(t))*2*sin(t)**2*2*pi/n
        assert abs(boundary-2*x*u*volume) < 1.e-10
    print("outward sign, strict inequality and zero real exponent checked")


def recovery():
    # Coordinates for Re(t*Z_j) in an arbitrary basis of four real rows.
    basis = Matrix([[3, 2, 1, 4], [1, 0, 0, 1],
                    [3, 1, 4, -2], [2, 1, 1, -2]])
    change = Matrix([[3, 1], [-2, 4]])
    assert basis.det()*change.det() != 0
    def mult(x, y):
        return Matrix([[x, -y], [y, x]])
    b1, b2 = mult(-1, 3), mult(2, -4)
    m1, m2 = basis[:, :2]*change, basis[:, 2:]*change
    m0 = -(basis[:, :2]*b1+basis[:, 2:]*b2)*change
    b = -m1.row_join(m2).inv()*m0
    recovered = b[:2, :], b[2:, :]
    assert recovered == (change.inv()*b1*change, change.inv()*b2*change)
    for sign in (1, -1):
        v = change.inv()*Matrix([1, -sign*I])
        assert simplify(recovered[0]*v-(-1+3*sign*I)*v) == zeros(2, 1)
        assert simplify(recovered[1]*v-(2-4*sign*I)*v) == zeros(2, 1)
    for t in (Matrix([1, 0]), Matrix([-7, 3]), Matrix([0, 1])):
        assert (m1*t).row_join(m2*t).row_join(m0*t).rank() == 3
    print("exponent recovery and relation ranks checked under real basis changes")


if __name__ == "__main__":
    scalar()
    conormal()
    recovery()
