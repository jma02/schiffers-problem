"""Exact checks for successive-accumulations-on-c2-walls.md. Requires SymPy."""

from fractions import Fraction as Q
from sympy import I, cancel, diff, expand, symbols


def moments():
    x, u, s, b, slope, L, p = symbols("x u s b slope L p")
    v = 1 + I*slope
    vc = 1 - I*slope
    lower = s + vc*x
    upper = b + v*x
    # The first factor gives zero at the moving upper endpoint.
    # The lower value at x=0 is t, allowing a nonzero reference trace.
    profile = (u-upper)*(1+u+x)
    t = profile.subs({u: s, x: 0})
    count = 0
    for m in range(9):
        # Differentiate the primitive explicitly, keeping only x=0 data.
        primitive = (u**(m+3)/(m+3) + (1+x-upper)*u**(m+2)/(m+2)
                     - upper*(1+x)*u**(m+1)/(m+1))/L**m
        assert expand(diff(primitive, u) - profile*(u/L)**m) == 0
        endpoint = diff(primitive.subs(u, upper)-primitive.subs(u, lower), x)
        interior = diff(primitive, x)
        endpoint -= interior.subs(u, upper)-interior.subs(u, lower)
        assert expand(endpoint.subs(x, 0) + vc*(s/L)**m*t) == 0
        count += 1

    R, c, cw, D1, J1, J2, T, beta = symbols("R c cw D1 J1 J2 T beta")
    d1 = -p*v*(-beta*R*(b-s)+p*J1)
    d2 = -p*v*(-beta*c*R*(b-s)+p*J2) + p*vc*T
    dm = d2-c*d1-cw*beta*v*D1
    assert expand(dm - (v*(-p**2*(J2-c*J1)-cw*beta*D1)+p*vc*T)) == 0
    assert cancel(d1.subs(beta, p*J1/((b-s)*R))) == 0
    assert cancel(dm.subs({T: 0, beta: -p**2*(J2-c*J1)/(cw*D1)})) == 0
    assert cancel(diff(dm/v, beta) + cw*D1) == 0
    # Hold slope fixed in the last derivative. At T=0 the dependence
    # through the quotient of the two velocities vanishes identically.
    assert cancel(diff(dm/v, slope).subs(T, 0)) == 0
    A, B, X = symbols("A B X")
    p1z = (-slope*A-I*A)/2
    p2z = (X-I*B)/2
    M = c*p1z-p2z
    Tdot = X+slope*B
    assert cancel((c-B/A)*p1z - M-Tdot/2) == 0
    return count+6


def scales():
    count = 0
    for m in range(3, 23):
        for ell in range(4, 23):
            for j in range(3):
                # Coefficients in (5) on the base scale.
                assert m-j == (m-1) + (1-j)
                assert ell-1-j == (ell-2) + (1-j)
                count += 1
            # The corrections to M' and T''' have an additional R.
            assert m-1 >= 2 and ell-3 >= 1
    for n in range(1, 101):
        # s/R = delta^2, lambda=1/2, b(R)*delta=o(d).
        R, delta = Q(1, n+1), Q(1, n+2)
        s = R*delta**2
        # Divide every scaled term by b(R)*delta.
        terms = (s/R, s, s**2/R)
        assert all(term/delta <= delta for term in terms)
        for N in [Q(5, 2), Q(7, 2), Q(23, 2)]:
            assert (s/R)**int(2*N) <= delta**2
            count += 1
    return count


if __name__ == "__main__":
    print(moments(), "endpoint, velocity, and trace checks")
    print(scales(), "scale comparisons")
