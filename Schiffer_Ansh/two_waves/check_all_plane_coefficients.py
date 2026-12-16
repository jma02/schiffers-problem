"""Symbolic checks for all-plane-wave-coefficients-in-the-plane.md.
Requires SymPy. These identities do not test analytic continuation or convergence.
"""
from sympy import (I, Matrix, symbols, diff, expand, eye, simplify, Function)


def continuation():
    m, n, t, L, C = symbols("m n t L C")
    # Both kernels add the same incoming minus outgoing term each turn.
    def turn(j):
        return Matrix([[1-j, j], [-j, 1+j]])
    assert turn(0) == eye(2)
    assert (turn(n)*turn(m)-turn(n+m)).applyfunc(expand) == Matrix.zeros(2)
    f = (1-m)*t + m*L/t
    g = (1+m)/t - m*t*C
    assert simplify(Matrix([f, g]).jacobian([t, m]).det().subs(m, 0)
                    - (L/t**3-t*C)) == 0
    print("turn law and scalar Jacobian passed")


def determinant():
    sig, s, t = symbols("sigma s t")
    a, b, c, d, h, j, u, v = symbols("a b c d h j u v")
    # Express the upper block in basis A,B and the lower in conjugate basis.
    # (a,b) coordinate A_s and (c,d) coordinate its conjugate.
    V1 = Matrix([1, 0, -1, 0])
    V2 = Matrix([sig+s*a, s*b, sig+s*c, s*d])
    V3 = Matrix([h, j, u, v])
    V4 = Matrix([-1, t**(-2), 1, -t**2])
    val = expand(Matrix.hstack(V1, V2, V3, V4).det())
    assert expand(val.subs(t, 2) - 4*val.coeff(t, 2)
                  - val.coeff(t, -2)/4) == 0
    # Det(V1,V2,(B,0),(0,bar B)) vanishes iff (8) holds.
    rhs = Matrix.hstack(V1, V2, eye(4)[:, 1], eye(4)[:, 3]).det()
    assert expand(rhs + 2*sig+s*(a+c)) == 0
    x, y, z, w = [Function(k)(s) for k in "xyzw"]
    delta = x*w-y*z
    assert expand(diff(delta, s) - (diff(x, s)*w-diff(y, s)*z)
                  - (x*diff(w, s)-y*diff(z, s))) == 0
    print("four columns, radial determinant and exchanged derivative passed")


def laplace():
    r, k, N, u, j = symbols("r k N u j", positive=True)
    sig = (N-1)/2
    P = u*(u-2*I*k)
    assert expand((I*k-u)**2+k**2-P) == 0
    assert expand(sig*diff(P, u)+(N-1)*(I*k-u)) == 0
    # Radial operator conjugated by exp(i*k*r).
    f = r**(-j-sig)
    lhs = (diff(f, r, 2)+(2*I*k+(N-1)/r)*diff(f, r)+(N-1)*I*k*f/r)
    rhs = f*((j+sig)*(j+sig+2-N)/r**2-2*I*k*j/r)
    assert simplify(lhs-rhs) == 0
    print("transverse symbol, axial integration and Hankel recurrence passed")


def operators():
    x, y, k, g = symbols("x y k g", real=True)
    z, zc = x+I*y, x-I*y
    F = Function('F')(x, y)
    def D(f):
        return (diff(f, x)-I*diff(f, y))/2
    def E(f):
        return (diff(f, x)+I*diff(f, y))/2
    def rot(f):
        return x*diff(f, y)-y*diff(f, x)
    def on_shell(f):
        return expand(expand(f).subs(diff(F, x, 2), -k*k*F-diff(F, y, 2)))
    parabola = z*D(D(F))+zc*E(E(F))+(D(F)+E(F))/2+k*k*x*F/2
    assert on_shell(parabola+rot(diff(F, y))-diff(F, x)/2) == 0
    angular = ((z*z+g)*D(D(F))+(zc*zc+g)*E(E(F))
               + z*D(F)+zc*E(F)+k*k*(x*x+y*y)*F/2)
    assert on_shell(angular+rot(rot(F))-g*(D(D(F))+E(E(F)))) == 0
    a, b, c, d, h = symbols("a b c d h")
    assert expand(b*(h*d-c)-d*(h*b-a)-(a*d-b*c)) == 0
    print("parabolic and angular operators and Fourier determinant passed")


if __name__ == '__main__':
    continuation()
    determinant()
    laplace()
    operators()
