"""Local checks for one-mixed-field-for-all-directions.md.

Run with Python, SymPy and mpmath. These tests do not replace the proof
of continuation or the uniqueness assertions.
"""
import sympy as sp
import mpmath as mp
from math import factorial


def jets():
    # P_t = p, Q_t = r p, v = r u on the graph. Work in arbitrary
    # tangential dimension without assuming z derivatives of T are zero.
    p, r, u, a, b, w, L, h = sp.symbols('p r u a b w L h', nonzero=True)
    # a = v_t-r u_t, b = v_s-r u_s, w = Q_tt-r P_tt
    d = -h*u/p + h**2*L
    residual = w*d**2/2+h*d*a
    assert sp.expand(residual).coeff(h, 2) == w*u**2/(2*p**2)-u*a/p
    for n in range(2, 10):
        slope = sp.symbols(f't0:{n-1}')
        dot = sum(t**2 for t in slope)
        dr = [(a*t + (b if j == 0 else 0))/u for j, t in enumerate(slope)]
        mixed = [p*g-t*w for t, g in zip(slope, dr)]
        trace = (dot-1)*w+2*sum(t*g for t, g in zip(slope, mixed))
        # If the trace difference and second displacement vanish, (10) holds.
        assert sp.simplify(trace.subs(w, 2*p*a/u)-2*p*(slope[0]*b-a)/u) == 0
    print("Second displacement and trace elimination in dimensions 2 to 9")


def angular():
    # Gaussian pole coordinates. The omitted higher terms of the spherical
    # Jacobian and sqrt(1-|y|^2/4) start two degrees later.
    x, y, z, t, c, d = sp.symbols("x y z t c d")
    for m in range(20):
        j = (m+1)//2
        amp = x**m*(1+c*x+d*y+sp.I*(t*x+z*y))
        for l in range(j):
            assert amp.subs({x: 0, y: 0}) == 0
            amp = sp.diff(amp, x, 2)+sp.diff(amp, y, 2)
        actual = amp.subs({x: 0, y: 0})
        target = factorial(2*j)*((c+sp.I*t) if m % 2 else 1)
        assert sp.expand(actual-target) == 0
    print("Angular leading coefficient for pole orders 0 to 19")


def wronskians():
    t, X = sp.symbols("t X")
    a, b, c, d, e, f, g, j = sp.symbols("a b c d e f g j")
    u = (a+b*t)*X+(c+d*t)/X
    v = (e+f*t)*X+(g+j*t)/X
    wt = sp.expand(u*sp.diff(v, t)-v*sp.diff(u, t))
    ws = sp.expand(sp.I*X*(u*sp.diff(v, X)-v*sp.diff(u, X)))
    assert t not in wt.free_symbols
    assert X not in ws.free_symbols
    assert set(sp.Poly(sp.expand(X**2*wt), X).as_dict()) == {(0,), (2,), (4,)}
    assert sp.Poly(ws, t).degree() == 2
    print("Two affine amplitudes give the separated determinants in (10)")


def graph():
    # A nonconstant limiting graph with a gap below 2.
    # P = cos(a s) sin(b t)+cos(c s+d t) is real Helmholtz.
    mp.mp.dps = 75
    I = mp.j
    a, b = mp.mpf(4)/5, mp.mpf(3)/5
    c, d = mp.mpf(7)/25, mp.mpf(24)/25
    assert abs(a*a+b*b-1)+abs(c*c+d*d-1) < mp.mpf('1e-70')
    # The first surviving exponent at the root t=0 is a-c.
    for Y in [40, 65, 100]:
        s = -I*Y
        scale = mp.exp(-(a-c)*Y)
        P = lambda t: mp.sin(b*t)+mp.cos(c*s+d*t)/mp.cos(a*s)
        T = mp.findroot(P, -scale/b)
        assert abs(T/scale+1/b) < 10*scale
        assert abs(P(0)) > mp.exp(-2*Y)*mp.exp(Y)
    # The two shifted groups in (11) are disjoint.
    freq = [sp.Rational(l, 121) for l in range(-120, 121)]
    assert len({x+k for x in freq for k in (-1, 1)}) == 2*len(freq)
    print("Dominant pair graph, exponent gaps and shifted groups")


if __name__ == "__main__":
    jets()
    angular()
    wronskians()
    graph()
