"""Checks for incompatible-entire-fields-on-a-curved-wall.md.

Requires SymPy and mpmath. The tests check expansions and frequency
arithmetic. They do not certify absence of common analytic branches.
"""
from fractions import Fraction as F
from math import factorial
import mpmath as mp
import sympy as sp


def polynomial(m, sign, q):
    return sum(factorial(m)*(-sign*sp.I/2)**j*q**(m-2*j) /
               (factorial(j)*factorial(m-2*j)) for j in range(m//2+1))


def hermite():
    q, x, y, t = sp.symbols('q x y t')
    # Unit covector with tangential component 3/5.
    ell = (3*x+4*y)/5
    for m in range(1, 17):
        plus = polynomial(m, 1, q)
        minus = polynomial(m, -1, q)
        rot = sp.expand_complex(sp.exp(sp.I*sp.pi/4))
        assert sp.expand(plus-sp.expand(rot**m)*
                         sp.hermite_prob(m, q/rot)).simplify() == 0
        assert sp.Poly(plus, q, extension=sp.I).gcd(
            sp.Poly(minus, q, extension=sp.I)).degree() == m % 2
        assert sp.Poly(plus, q, extension=sp.I).is_sqf
        if m <= 9:
            term = sp.expand((ell+3*t/5)**m)
            projected = 0
            for j in range(m//2+1):
                projected += (-sp.I/2)**j*term.subs({x: 0, y: 0})/factorial(j)
                term = sp.diff(term, x, 2)+sp.diff(term, y, 2)
            assert sp.expand(projected-polynomial(m, 1, 3*t/5)) == 0
    print("Hermite rotations and common roots through order 16 checked")


def wave(m, x, y):
    # On S^2 with normalized measure and density (i theta_y)^m.
    def sinc_at(t):
        r = mp.sqrt(x*x+t*t)
        return mp.sin(r)/r
    return mp.diff(sinc_at, y, m)


def scales():
    mp.mp.dps = 55
    u, q, y = map(mp.mpf, ['.29', '.62', '.87'])
    worst1 = worst2 = 0
    for m in range(1, 8):
        lead = mp.exp(mp.j*(u+mp.mpf('.4')))*mp.j**m/(2*mp.j)
        pm = sum(mp.factorial(m)*(-mp.j/2)**j*q**(m-2*j) /
                 (mp.factorial(j)*mp.factorial(m-2*j))
                 for j in range(m//2+1))
        T = 2*mp.pi*10**7+mp.mpf('.4')
        r = T+u
        eta = q/mp.sqrt(T)
        first = T**(1+mp.mpf(m)/2)*wave(m, r*mp.cos(eta), r*mp.sin(eta))
        err = abs(first-2*mp.re(lead*pm))
        worst1 = max(worst1, err)
        if m % 2:
            j = (m-1)//2
            pj = mp.factorial(m)*(-mp.j/2)**j/mp.factorial(j)
            second = T**(j+2)*wave(m, r, y)
            worst2 = max(worst2, abs(second-2*mp.re(lead*pj)*y))
    print("Spherical derivative examples, absolute errors at the two scales",
          float(worst1), float(worst2))
    assert worst1 < mp.mpf('.0002') and worst2 < mp.mpf('.0002')


def products():
    freq = [F(n, 40) for n in range(-39, 40)]
    translated = [a+j for a in freq for j in (-1, 1)]
    assert len(set(translated)) == 2*len(freq)
    assert set(translated).isdisjoint({-2, 0, 2})
    print("Frequency separation checked for", len(freq), "longitudinal values")


if __name__ == "__main__":
    hermite()
    scales()
    products()
