"""Supporting checks for several collinear segments. Requires SymPy and mpmath."""
from fractions import Fraction as F

import mpmath as mp
import sympy as sp


def signed_poles():
    a, b, w, S, v, u = sp.symbols("a b w S v u", nonzero=True)
    # a*b = -lambda. These are the singular factors after dropping
    # analytic translation factors which equal one at the pole.
    horizontal = a / (w - a) / w
    vertical = -a / (a*b/w - a) / w
    assert sp.simplify(vertical - 1/(w-b)) == 0
    assert sp.limit((w-a)*horizontal, w, a) == 1
    assert sp.limit((w-a)*(horizontal+vertical.subs(b,a)), w, a) == 2

    def p(z):
        return 1 - (z+1/z)/2

    assert sp.simplify(p(u/S)-p(v/S)+(u-v)*(u*v-S**2)/(2*S*u*v)) == 0
    assert sp.simplify(p(u/S).diff(S).subs(S,1) + p(1/u/S).diff(S).subs(S,1)) == 0
    for q in (sp.I, -sp.I):
        C = q*(1/S-S)
        assert sp.simplify(C**2-4+(1/S+S)**2) == 0
        assert sp.simplify(1-2*p(q/S)+1-C) == 0
        assert sp.simplify(q*S+1/(q*S)+C) == 0
        # Plane difference has the same characteristic traces
        # after reflection at normal incidence.
        X, Y = sp.symbols("X Y")
        f = sp.exp(a*(X-Y))-sp.exp(-a*(X-Y))
        assert sp.simplify(f+f.xreplace({X:Y,Y:X})) == 0
    print("Signed poles, projections and normal-incidence cancellation passed")


def counts():
    w = F(21,20)
    # Uniform proof after division by N >= 2000.
    assert (F(101,100)+(1+w)/2000)**2 < w*F(999,1000)**2
    assert w*F(998,1000) > 1
    for g in range(1,501):
        N, b = 1000*(g+1), 1010*(g+1)
        n = N-2*g
        assert w*n > N > n and 2*N-2*b < 0
        assert (b+1+w)**2 / w < (N-g+1)**2
        if g in (1,2,3,10,31,100,500):
            # For i+(21/20)j < b, include the zero exponent.
            total = sum((20*b-21*j+19)//20 for j in range((20*b+20)//21))
            assert 2*total <= (b+1+w)**2 / w
        for H, v in ((1,0),(13,2),(101,100)):
            assert -n*v-N*(H-v)+w*n*H == (w*n-N)*H+(N-n)*v > 0
    print("Two-pole dimension bound and contact coefficients passed")


def integrals():
    mp.mp.dps = 48
    for b in [0, 2, 1j, -3j, 2+4j, mp.mpc("0.01","5")]:
        lhs = mp.quad(lambda x: mp.exp((1+1j*x)**2/2)/(1+b+1j*x),
                      [-18,-6,-3,0,3,6,18])/(2*mp.pi)
        rhs = mp.exp(b*b/2)*mp.erfc(b/mp.sqrt(2))/2
        assert abs(lhs-rhs) < mp.mpf("1e-37") and lhs.real > 0
    for b in [500, 500j, 300+400j]:
        f = mp.exp(b*b/2)*mp.erfc(b/mp.sqrt(2))/2
        assert abs(b*f*mp.sqrt(2*mp.pi)-1) < mp.mpf("0.000005")
    # Two symmetric intervals [-B,-A] and [A,B] have numerator z.
    # Substitute x^2=A^2+(B^2-A^2)sin^2(t) in the positive half.
    for A, B in [(1,2), (2,10), (4,5)]:
        z = mp.mpc("3","1.25")
        f = mp.quad(lambda t: 2*z/(z*z-A*A-(B*B-A*A)*mp.sin(t)**2),
                    [0,mp.pi/2])/mp.pi
        exact = z/(mp.sqrt(z*z-A*A)*mp.sqrt(z*z-B*B))
        assert abs(f-exact) < mp.mpf("1e-40")
    print("Shifted Gaussian limits and two-slit Cauchy transforms passed")


if __name__ == "__main__":
    signed_poles()
    counts()
    integrals()
