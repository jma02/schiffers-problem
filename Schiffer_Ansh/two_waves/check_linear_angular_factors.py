"""Checks for linear-angular-factors-at-rank-three.md.

Requires SymPy. These check identities, not the global continuation argument.
"""
import sympy as sp
from sympy import I, Rational as R


def vanishes(expr):
    assert sp.cancel(expr) == 0, sp.factor(expr)


def elimination():
    # A=F_z+W' B, B'=W' (P2)_w and F_zw=0 give (5).
    s, z2, m, w2, w3, w4, h, j = sp.symbols("s z2 m w2 w3 w4 h j")
    W = s+w2*m+w3*m**2/2+w4*m**3/6
    B = (h-W**2*j-z2)/sp.diff(W, m)
    # The differentiated identity holds if the second equation for B does.
    vanishes(z2+sp.diff(W*B, m)-h-W*(sp.diff(B, m)-W*j))
    u, v, L, M, a, b = sp.symbols("u v L M a b")
    diff = (a-b)*(L*u+M*v)-(a*L+b*M)*(u-v)
    vanishes(diff-(L+M)*(a*v-b*u))
    print("Graph elimination and two orientations of the final row test")


def curved():
    x, a, b, r = sp.symbols("x a b r")
    E = (1/(x-b)-1/(x-a)-1/x)/2
    Z = sp.cancel((1/(x-b)-1/(x-a)+r/x)*x*(x-b)*(x-a))
    vanishes((E+(r+1)/(2*x))*2*x*(x-b)*(x-a)-Z)
    # Reduce the two derivatives modulo the quadratic, allowing repeated roots.
    def rem(f):
        num = sp.cancel((sp.diff(f, x)+E*f)*2*x*(x-a)*(x-b)**2)
        return sp.cancel(sp.rem(num, Z, x)).expand()
    arr = sp.Matrix([[rem(f).coeff(x,j) for f in [1, x]] for j in range(2)])
    vanishes(arr.det()+a*b**2*(a-b)**3*(r-1)*(r+1)/r**3)
    print("Two independent constraints at the critical points, including a double root")


def sine():
    x = sp.symbols('x')
    for lam, mu in [(R(0), R(1)), (R(3,5), R(4,5)), (R(5,13), R(12,13)),
                    (R(1,2), sp.sqrt(3)/2)]:
        D = 1-lam
        a = lam/D
        sx = (1/(x-1)-1/(2*x))/(I*D)
        tx = 1/(2*I*mu*x)
        zx, wx = sx+I*tx, sx-I*tx
        W = sp.cancel(wx/zx)
        W2 = sp.cancel(sp.diff(W, x)/zx)
        vanishes(W.subs(x, 1)-1)
        vanishes(W2.subs(x, 1))
        assert sp.simplify(sp.diff(W2, x).subs(x, 1)) != 0
        E = a/(x-1)-(a+1)/(2*x)
        vanishes(I*lam*sx-I*mu*tx-E)
        for sign, dx in ((1, zx), (-1, wx)):
            u1, u2 = (I*lam+sign*mu)/2, (I*lam-sign*mu)/2
            u0 = I/2
            # H = exp(i lam s) (exp(i mu t)-exp(-i mu t)) + exp(i s).
            Hz = (u1-u0)*x-(u2-u0)
            Hzz = (u1**2-u0**2)*x-(u2**2-u0**2)
            vanishes(sp.diff(Hz, x)+E*Hz-Hzz*dx)
            if a == 1:
                h = (x-1)/x
                assert sp.simplify(sp.residue(h*x*dx, x, 0)) != 0
                assert sp.simplify(sp.residue(h*Hzz*dx, x, 0)) == 0
            if lam == 0:
                vanishes(Hzz/(1-x)+R(1,2))
    print("Sine graph derivatives, critical slope, residue and normal incidence")


if __name__ == "__main__":
    elimination()
    curved()
    sine()
