"""Exact tests for current-balance-on-every-slice.md. Run with SymPy."""

from sympy import Matrix, Rational, Symbol, diff, expand, integrate, simplify, sqrt, symbols


def disk():
    # x=s, y=t. S=(1-r^2)^2 times six independent polynomials in the disk.
    s, t = symbols("s t", real=True)
    h = sqrt(1 - s**2)
    S = Matrix([1, s, t, s*t, s**2, t**2]) * (1 - s**2 - t**2)**2
    js, jt = S.diff(t), -S.diff(s)
    assert js.diff(s) + jt.diff(t) == Matrix.zeros(6, 1)
    for sign in (-1, 1):
        for F in [S, js, jt]:
            assert F.subs(t, sign*h).applyfunc(simplify) == Matrix.zeros(6, 1)
    for flux in js:
        assert simplify(integrate(expand(flux), (t, -h, h))) == 0
    # The same entry's powers may weight a current, as in (5).
    for power in [1, 2]:
        assert simplify(integrate(expand(S[2]**power*js[2]), (t, -h, h))) == 0
    # (3) is on the outer boundary even for nonzero interior values.
    x = Rational(1, 4)
    left, right = -h-x, h-x
    jumps = [(S.subs(t, x+d)-S.subs(t, x))/d for d in (left, right)]
    total = (-left*jumps[0]+right*jumps[1])/(right-left)
    assert total.applyfunc(simplify) == Matrix.zeros(6, 1)


def best(derivatives):
    plus = sorted([1/d for d in derivatives if d > 0], reverse=True)
    minus = sorted([-1/d for d in derivatives if d < 0], reverse=True)
    m = min(len(plus), len(minus))
    return sum(plus[:m])+sum(minus[:m])


def cubic():
    t = Symbol("t")
    g = (t+2)*t*(t-1)
    roots = [-2, 0, 1]
    assert all(g.subs(t, r) == 0 for r in roots)
    d = [diff(g, t).subs(t, r) for r in roots]
    assert d == [6, -2, 3]
    assert best(d) == Rational(5, 6)
    assert best(d[::2]) == 0
    assert best(d[:2]) == Rational(2, 3)


def sharp_count():
    # One line. C=(-1,1), g=(1-t^2)^2 there. On either side use
    # g=-4(t+1)^2 for t<-1 and 4(t-1)^2 for t>1. This is C^1.
    t, z = symbols("t z", positive=True)
    g = (1-t**2)**2
    for a, branch in [(-1, -4*(t+1)**2), (1, 4*(t-1)**2)]:
        assert (g-branch).subs(t, a) == diff(g-branch, t).subs(t, a) == 0
    # z = sqrt(u), 0<z<1. The exterior derivative 4z is larger
    # than the interior positive derivative 4z*sqrt(1-z).
    for r in [-sqrt(1-z), sqrt(1-z)]:
        assert simplify(g.subs(t, r)-z**2) == 0
        assert simplify(diff(g, t).subs(t, r)+4*r*z) == 0
    assert diff(4*(t-1)**2, t).subs(t, 1+z/2) == 4*z
    assert integrate(2/(4*z*sqrt(1-z))*2*z, (z, 0, 1)) == 2


if __name__ == "__main__":
    disk()
    cubic()
    sharp_count()
    print("Six streams, weighted slice integrals, cubic weights and exact length 2 passed.")
