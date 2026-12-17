"""Checks for at-most-one-frequency-for-rank-three.md.

Uses SymPy and mpmath. These are algebra and asymptotic checks only.
"""
import sympy as sp
import mpmath as mp


def vertical():
    h, t, k, l = sp.symbols("h t k l")
    a, b, c, d = sp.symbols("a b c d")
    U, V = a+b*t, c+d*t
    u = U*sp.sin(k*h)/k
    v = V*sp.sin(l*h)/l
    A = u*sp.diff(v, t)-v*sp.diff(u, t)
    B = u*sp.diff(v, h)-v*sp.diff(u, h)
    assert sp.simplify(sp.diff(B, h)-(k**2-l**2)*u*v) == 0
    assert sp.simplify(A.series(h, 0, 3).coeff(h, 2)-(a*d-b*c)) == 0
    assert sp.simplify(B.series(h, 0, 4).coeff(h, 3)
                       -(k**2-l**2)*U*V/3) == 0
    print("Vertical graph at a simultaneous zero: quadratic and cubic terms")


def resonance():
    s, y, k = sp.symbols("s y k", real=True)
    # P=sin(y) and Q=sin(s)sin(sqrt(3)y)/sqrt(3) have radii 1,2.
    # With leading u=2cos(s) and v=sin(2s), P_y*v-Q_y*u=0 at y=0.
    Q = sp.sin(s)*sp.sin(sp.sqrt(3)*y)/sp.sqrt(3)
    assert sp.simplify(sp.diff(Q, y, 2)+sp.diff(Q, s, 2)+4*Q) == 0
    assert sp.trigsimp(sp.sin(2*s)-sp.diff(Q, y).subs(y, 0)*2*sp.cos(s)) == 0
    assert sp.simplify(sp.diff(sp.sin(y)-sp.sin(sp.sqrt(3)*y)/sp.sqrt(3),
                               y, 3).subs(y, 0)) == 2
    D = k-s
    assert sp.simplify(((k**2-s**2)+D**2)/(2*D)-k) == 0
    print("First-order resonance at 1 and 2 fails the transverse sine test")


def bessel_field(s, y):
    # sin(y) + (d_y + d_y^4)J_0(sqrt(s^2+y^2)).
    r = mp.sqrt(s*s+y*y)
    J = lambda m: mp.besselj(m, r)
    deriv = -J(1)*y/r
    fourth = 3*J(2)/r**2 - 6*y**2*J(3)/r**3 + y**4*J(4)/r**4
    return mp.sin(y)+deriv+fourth


def scaling():
    mp.mp.dps = 48
    I, pi = mp.j, mp.pi
    c = mp.exp(-I*pi/4)/mp.sqrt(2*pi)
    x, y = mp.mpc(3, "-1.1"), mp.mpc(".3", ".7")
    g = lambda z: mp.besselj(0, mp.sqrt(x*x+z*z))
    assert abs(bessel_field(x, y)-mp.sin(y)-mp.diff(g, y)
               -mp.diff(g, y, 4)) < mp.mpf('1e-38')
    # c1=i*c and C=-3*c, so exp(i*w*)=i/c at the double cancellation.
    star = -I*mp.log(I/c)
    root = lambda w: -(-3*c)*mp.exp(I*w)/(1+I*c*mp.exp(I*w))
    radius = mp.mpf(".24")
    worst = [0, 0, 0]
    for order in (6, 8):
        L = 2*pi*10**order
        center = L-I*mp.mpf('1.5')*mp.log(L)
        integral = 0
        errs = [0, 0, 0]
        for j in range(16):
            h = radius*mp.exp(2*pi*I*j/16)
            w = star+h
            s = center+w
            limit = mp.sin(y)+I*c*y*mp.exp(I*w)
            guess = root(w)
            # Solve for the rescaled small root on the boundary circle.
            val = mp.findroot(lambda v: L*bessel_field(s, v/L), guess,
                              tol=mp.mpf("1e-32"))
            errs = [max(a, b) for a, b in zip(errs, (
                abs(bessel_field(s, y)-limit),
                abs(L*bessel_field(s, 0)+3*c*mp.exp(I*w)),
                abs(val-guess)))]
            integral += val*h/16
        # Residue of 3*c exp(i*w)/(1+i*c exp(i*w)) is -3.
        print("L/(2 pi)", 10**order, "errors", [float(e) for e in errs],
              "contour mean", mp.nstr(integral, 8))
        assert abs(integral+3) < mp.mpf(".002")
        if order == 8:
            assert all(e < prev/20 for e, prev in zip(errs, worst))
            assert max(errs) < mp.mpf(".0002")
        worst = errs


if __name__ == "__main__":
    vertical()
    resonance()
    scaling()
