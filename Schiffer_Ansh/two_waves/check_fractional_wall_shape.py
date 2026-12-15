"""Exact algebra and sample arithmetic for the fractional wall argument."""
from fractions import Fraction
from math import gcd
import sympy as S


def shape():
    x, u, a, re, im, C, Sine = S.symbols("x u a re im C Sine", real=True)
    # a_i = i*a. The leading physical field is 2 Re(a_i z**h).
    for h in range(1, 13):
        physical = 2*S.re(S.I*a*(x+S.I*u)**h).expand(complex=True)
        derivative = S.diff(physical, u).subs(u, 0)
        assert S.expand(derivative+2*h*a*x**(h-1)) == 0
        assert S.expand(derivative.subs(x, -1)+2*h*a*(-1)**(h-1)) == 0
    pair = S.Matrix([re, S.re((re+S.I*im)*(C+S.I*Sine))])
    assert pair.jacobian([re, im]).det() == -Sine
    print("Derivative signs and the phase determinant checked")


def orders():
    count = 0
    for h in range(1, 9):
        for q in range(2, 15):
            for p in range((h+1)*q+1, (h+5)*q):
                if gcd(p, q) != 1:
                    continue
                beta = Fraction(p, q)
                for m in range(2, 32):
                    lower = h+beta*(m-1)
                    mu = beta*m
                    if mu.denominator == 1:
                        assert m % q == 0
                        assert lower.denominator != 1
                        order = int(lower)+1
                    elif lower.denominator == 1:
                        assert (m-1) % q == 0
                        order = int(lower)
                    else:
                        continue
                    assert (mu-order == beta-h) == (mu.denominator != 1)
                    assert beta <= Fraction(order-h, m-1)
                    assert order >= (h+1)*m
                    count += 1
    print(count, "admissible order comparisons checked with rational arithmetic")


if __name__ == "__main__":
    shape()
    orders()
