"""Exact checks for the opposite-direction argument. Requires SymPy."""
from fractions import Fraction as F
import sympy as sp


def example():
    c = [0, 6, 12]
    t, r = F(1, 4), F(1, 16)
    assert r/(1-t)**2 == F(1, 9)
    assert 1-r/t**2 == 0
    args = [z+1/(t-z) for z in c]
    assert args == [4, 6-F(4, 23), 12-F(4, 47)]
    assert all(abs(args[0]-z) > 1 for z in c)
    assert len(set(x+r/(x-t) for x in args)) == 3


def check_coefficients():
    x, D, v, H, a, c, r, L = sp.symbols("x D v H a c r L")
    # The exact numerator is linear in displacement times T+a*S.
    T, S = sp.symbols("T S")
    assert sp.cancel((1/T**2-1/(a*S)**2)*T**2*(a*S)**2
                     + (T-a*S)*(T+a*S)) == 0
    y = x/(a+D*x+L*x**2)
    cubic = sp.series(2*v*y**2+H*y**3, x, 0, 4).removeO()
    assert sp.cancel(a**3*cubic.expand().coeff(x, 3)-(H-4*v*D)) == 0
    f1 = c + v*x + r*x**2
    omega = sp.expand(sp.diff(f1, x)/x+f1/x**2)
    assert omega.coeff(x, -1) == 2*v
    assert omega.coeff(x, 0) == 3*r


def count():
    # Two weighted orders at four pairs, for a range of shift set sizes.
    for n in (1, 2, 5, 20, 100):
        for d in (F(1, 2), F(1, 10), F(1, 300)):
            tau = d/(4*n)
            assert (2-d*tau/2)**2+2*n*tau**2 < 4
            assert 2-d*tau/2+d*tau > 2
        for a in (20, 31, 42):
            for b in range(a+1, a+10):
                basic = sum(a-2*j for j in range((a+1)//2))
                combined = sum(max(a-2*j-2*n*r, b-2*j-(2*n+1)*r, 0)
                               for j in range(n) for r in range(b//(2*n)+1))
                assert combined-basic <= n*(b-a)*(b-a+1)//2


if __name__ == "__main__":
    example()
    check_coefficients()
    count()
    print("Passed: critical example, shift bound, residue and four-pair count.")
