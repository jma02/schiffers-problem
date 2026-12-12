"""Symbolic and numerical checks for two-waves-and-eccentric-circles.md.

Requires SymPy and mpmath. The proof does not rely on numerical tests.
"""

import sympy as sp
import mpmath as mp


def geometry():
    # Parameterize the smaller absolute root by v_* = -u, 0 < u < 1.
    c, u, v = sp.symbols("c u v", positive=True)
    radius_sq = (1+c*u)*(u+c)/u
    assert sp.simplify(radius_sq - (1+c)**2 - c*(1-u)**2/u) == 0
    first = 1/v
    second = c + radius_sq/(v-c)
    assert sp.simplify((second-first).subs(v, -u)) == 0
    ratio = (sp.diff(second, v) / sp.diff(first, v)).subs(v, -u)
    assert sp.simplify(ratio - u*(1+c*u)/(u+c)) == 0
    assert sp.simplify(1-ratio - c*(1-u**2)/(u+c)) == 0
    print("Meeting and derivative ratio verified.")


def leading_equation():
    t, x, xi, p, b, ell = sp.symbols("t x xi p b ell", positive=True)
    for j in range(11):
        term = t**(-ell)*(x/t)**j
        residual = sp.diff(term, t, x) + p*sp.diff(b/t, t)*term
        normalized = -t**(ell+2)*residual.subs(x, t*xi)
        expected = j*(j+ell)*xi**(j-1) + p*b*xi**j
        assert sp.simplify(normalized-expected) == 0
    for order in range(-12, 13):
        coeff = {}
        for j in range(51):
            low = max(0, -order)
            i = j-low
            # Normalize pB to one in the analytic Bessel solution.
            coeff[j] = (0 if i < 0 else
                        (-1)**i/(sp.factorial(i)*sp.factorial(i+abs(order))))
            if j > 0:
                assert j*(j+order)*coeff[j] + coeff[j-1] == 0
    print("Mixed equation and both signs of the integer order verified.")


def hankel_jump():
    mp.mp.dps = 75
    worst = 0
    for j in range(-5, 6):
        m = abs(j)
        for radius in (mp.mpf("1.75"), mp.mpf("8.5")):
            # Upper half-turn of the argument and half-turn of the angle.
            end = radius*mp.exp(1j*(mp.pi-mp.mpf("1e-60")))
            for hankel, sign in ((mp.hankel1, -1), (mp.hankel2, 1)):
                jump = (-1)**j * hankel(m, end) - hankel(m, radius)
                worst = max(worst, abs(jump - 2*sign*mp.besselj(m, radius)))
    assert worst < mp.mpf("1e-50")
    print("Maximum sampled Hankel jump error", mp.nstr(worst, 5))


if __name__ == "__main__":
    geometry()
    leading_equation()
    hankel_jump()
