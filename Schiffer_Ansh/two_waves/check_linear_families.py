"""Algebra checks for linear-families-through-arbitrary-obstacles.md.
Requires sympy. These check calculations, not the scattering theorem.
"""

from fractions import Fraction
from sympy import symbols, log, diff, pi, sin, series, expand

s, V, C, D, E = symbols("s V C D E", positive=True)
radial = -(1 - V*s**2/4 + V**2*s**4/64)*log(s)/(2*pi) + C + D*s**2 + E*s**4
kernel = expand(-2*diff(radial, s)/s)
assert kernel.coeff(log(s)).subs(s, 0) == -V/(2*pi)
assert expand(kernel*s**2).coeff(s, 0) == 1/pi
a, b, e, u, v, w, rho, r, t = symbols("a b e u v w rho r t")
Ldiff = -a*s - b*s**2 - e*s**3
phase = u*s + v*s**2 + w*s**3
amp = rho*(rho+r*s+t*s**2)
bracket = series(amp*Ldiff*sin(phase), s, 0, 5).removeO().expand()
assert bracket.coeff(s, 0) == bracket.coeff(s, 1) == 0
assert bracket.coeff(s, 2) == -a*u*rho**2
assert expand(kernel*bracket).coeff(log(s)).coeff(s, 2) == V*a*u*rho**2/(2*pi)
print("Frozen Green function and the surviving logarithmic term checked.")

# Normal derivative kernel in 2D integrated over dyadic annuli.
for alpha in (Fraction(1, 8), Fraction(1, 2), Fraction(7, 8)):
    for d in (1, 2):
        for j in range(d+2):
            # Taylor coefficient of degree j has positive local exponent.
            assert 2 + d + alpha - 1 - j > 0
        # Next derivative yields a negative exponent before multiplying by s^(d+2).
        tail = 2 + d + alpha - 1 - (d+2)
        assert tail < 0 and d+2+tail == d+1+alpha
print("Integral exponents checked.")

for n in range(2, 10):
    for q in (1, 2, 7, 100):
        for p in (0, 3, 100):
            for m in (1, 2, 21):
                wave = 1 + q*(n-1) + (2*q-1)
                assert wave == q*(n+1)
                J = p + m + wave + 1
                M = p + m + J + wave + 2*J
                assert 2*J > p + m + J + wave
                assert M > p + m + J + wave + 2*J-1
print("Both parameter elimination inequalities checked.")
