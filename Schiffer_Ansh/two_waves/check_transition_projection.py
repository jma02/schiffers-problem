"""Exact checks for three-rows-at-the-transition.md. Requires SymPy."""
from sympy import (I, Matrix, Poly, expand, symbols, zeros)


def projection():
    z1, z2, a1, a2, c1, c2, s1, s2, n1, n2, n3, n4 = symbols(
        "z1 z2 a1 a2 c1 c2 s1 s2 n1 n2 n3 n4")
    data = Matrix([[z1, a1, c1, n1], [z2, a2, c2, n2],
                   [0, 0, -I*s1, n3], [0, 0, -I*s2, n4]])
    assert expand(data.det() - I*(z1*a2-z2*a1)*(n3*s2-n4*s1)) == 0
    t = symbols("t")

    def sine_row(x, y, j):
        return -x*(t**j-t**(-j))/(2*I)+y*(t**j+t**(-j))/2

    poly = Poly(expand(t**20*(s2*sine_row(n1, n2, 1)
                                - s1*sine_row(n3, n4, 20))), t)
    assert {i[0] for i in poly.monoms()} == {0, 19, 21, 40}
    mat = Matrix([poly.nth(i) for i in [0, 19, 21, 40]]).jacobian(
        [n1, n2, n3, n4])
    assert expand(mat.det()**2-(s1*s2)**4/16) == 0
    print("projected determinant and 40-angle bound verified")


def standing():
    # At opposite incidence the kernel of the real incident parts
    # is parametrized by beta = -conjugate(alpha).
    incident = Matrix([[1, 0, 1, 0], [0, -1, 0, 1]])
    ker = Matrix([[1, 0], [0, 1], [-1, 0], [0, 1]])
    assert incident.rank() == ker.rank() == 2
    assert incident*ker == zeros(2)
    assert Matrix([[1, -1], [I, I]]).det() == 2*I
    print("opposite incidence rank test verified")


if __name__ == "__main__":
    projection()
    standing()
