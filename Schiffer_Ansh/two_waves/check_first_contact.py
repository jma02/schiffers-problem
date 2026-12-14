"""Check the moving-coordinate identities and the horizontal singular term."""
import sympy as sp
import mpmath as mp


def check_identities():
    # Two exact parallel complex zero graphs for an exponential solution.
    p = sp.Rational(1, 4)
    U, z = sp.symbols("U z")
    a = sp.Rational(5, 3)
    for k in (1, 3):
        I = z - sp.I*sp.pi/k
        v = k*k*I/p
        field = sp.sinh(k*U - p*v/k)
        assert sp.simplify(field.subs(U, z)) == 0
        assert sp.simplify(field.subs(U, I)) == 0
        P = field - field.subs(U, a)
        J = (sp.cosh(k*U - p*v/k) - sp.cosh(k*a - p*v/k))/k
        assert sp.simplify(sp.diff(J, U) - P + P.subs(U, I)) == 0
        assert sp.simplify(sp.diff(P, z) + p*v.diff(z)*J) == 0
        lhs = sp.diff(P, U).subs(U, I)*I.diff(z) + p*(J.subs(U, z)-J.subs(U, I))*v.diff(z)
        assert sp.simplify(lhs - sp.diff(P, U).subs(U, z)) == 0
    print("Both differential equations and both common zero traces passed.")


def check_log():
    # Along the ray to a single source the complex squared distance
    # is (r-z)*(r-a). The physical one is (r-z)**2.
    mp.mp.dps = 80
    a, r = mp.mpf(20), mp.mpf(46)
    prev = mp.inf
    for q in (30, 120, 480, 1920, 7680):
        gap = mp.exp(-q)
        D = gap*(r-a)
        horizontal = mp.j*mp.hankel1(0, mp.sqrt(D))/4
        potential = mp.besselk(0, gap)/(2*mp.pi)
        ratio = horizontal/potential
        error = abs(ratio - mp.mpf("0.5"))
        assert error < prev and error < mp.mpf(3)/q
        prev = error
        print("log gap", -q, "horizontal/potential", mp.nstr(ratio, 12))
    assert prev < mp.mpf("0.001")


if __name__ == "__main__":
    check_identities()
    check_log()
