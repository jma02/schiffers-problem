"""Checks for two-plane-waves-projected-on-a-dirichlet-eigenspace.md.

Requires SymPy. All directions in the operator checks are rational.
"""
from sympy import (I, Matrix, Rational as Q, eye, zeros, kronecker_product,
                   cos, sin, integrate, symbols, pi, simplify, expand, limit)

X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, I], [-I, 0]])
Z = Matrix([[1, 0], [0, -1]])


def generators(n):
    if n <= 3:
        return [Z, X, Y][:n]
    prev = generators(n-2)
    return ([kronecker_product(Z, a) for a in prev] +
            [kronecker_product(g, eye(prev[0].rows)) for g in (X, Y)])


s = symbols("s", real=True)
for n in range(2, 7):
    g = generators(n)
    J = g[0]
    d = J.rows
    Id = eye(d)
    zero = zeros(d, 1)
    for u in (Q(0), Q(1, 500), Q(1, 2), Q(1)):
        c, t = (1-u*u)/(1+u*u), 2*u/(1+u*u)
        for b in g[1:]:
            Ga, Gb = c*J+t*b, c*J-t*b
            # Choose a normalized eigenvector of Ga via a half-angle.
            A = (Id+u*b)*Id[:, 0]/(1+u*u)**Q(1, 2)
            B = (Id-u*b)*Id[:, 0]/(1+u*u)**Q(1, 2)
            assert (Ga*A-A).expand() == (Gb*B-B).expand() == zero
            assert (A.H*A)[0] == (B.H*B)[0] == 1 and (A.H*B)[0] == c
            for sign, G in ((1, Ga), (-1, Gb)):
                # Test on the entire positive eigenspace, mode by mode.
                P = Id+G
                for M in (Id, J):
                    # Differentiate s M P times its exponential in each
                    # coordinate, factoring the exponential back out.
                    DQ = zeros(d)
                    LQ = -s*M*P
                    for j, Gj in enumerate(g):
                        coef = c if j == 0 else sign*t if Gj == b else 0
                        deriv = (int(j == 0)+I*s*coef)*M*P
                        deriv2 = (2*I*coef*int(j == 0)-s*coef**2)*M*P
                        DQ += -I*Gj*deriv
                        LQ -= deriv2
                    expected = J*P if M == Id else P+2*I*s*(c*Id-J)*P
                    assert (I*(DQ-s*M*P)-expected).expand() == zeros(d)
                    assert (I*LQ-2*c*M*P).expand() == zeros(d)
    print("Test columns and amplitudes passed, dimension", n)

assert Q(35, 144) > Q(2, 9)
assert (pi**2/4-1)/2 > Q(1, 36)
x = symbols("x", real=True)
m = integrate(sin(x)**2, (x, 0, pi))
assert integrate(cos(x)*sin(x), (x, 0, pi)) == 0
assert integrate(cos(x)**2, (x, 0, pi)) == m
fraction_x = abs(integrate((cos(x)+I*sin(x))*sin(x), (x, 0, pi)))**2/(m*pi)
assert fraction_x == Q(1, 2)
c = symbols("c", real=True)
fraction_y = (2+2*c)*m/((2-2*c)*m+(2+2*c)*m)
assert expand(fraction_x*fraction_y-(1+c)/4) == 0
constant_fraction = integrate(sin(x), (x, 0, pi))**2/(pi*m)
assert constant_fraction == 8/pi**2 > Q(1, 2)
r = symbols("r", positive=True)
# On rescaling the second interval, the vertical sine becomes sin(r*x).
cross = integrate(sin(x)*sin(r*x), (x, 0, pi), conds="none")
energy = integrate(sin(r*x)**2, (x, 0, pi))
assert simplify(limit(cross**2/(m*energy), r, 1, dir="+")) == 1
print("Constants and the two rectangle projections passed")
