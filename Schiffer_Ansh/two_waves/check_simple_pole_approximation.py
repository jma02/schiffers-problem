"""Exact checks of pole splitting and finite boundary interpolation."""
import sympy as s

z = s.symbols("z")
for m in (2, 3, 5, 8):
    # Front |z|>=1, Q=0 and an unwanted pole of order m at p.
    p = s.Rational(1, 3)
    A = z+1/(10*(z-p)**m) + 1/(8*z)
    # H has zeros of order 3 at 1 and 0, order 4 at infinity.
    H = z**3*(z-1)**3/((z-p)**m*(z+p)**(10-m))
    delta = s.Rational(1, 10**7)
    # For |z|>=1, |H| <= 8*(3/2)^10.
    assert delta*8*s.Rational(3,2)**10 < 1
    den = s.Poly((z-p)**m*(z+p)**(10-m)+delta*z**3*(z-1)**3, z)
    assert den.gcd(den.diff()).degree() == 0
    F = s.cancel(A/(1+delta*H))
    top, bot = s.fraction(F)
    assert bot.subs(z,p) and bot.subs(z,-p)
    assert s.degree(top,z)-s.degree(bot,z) == 1
    assert s.degree(s.gcd(bot,s.diff(bot,z)),z) == 0
    diff_top, diff_bot = map(lambda t:s.Poly(t,z), s.fraction(s.cancel(F-A)))
    assert diff_bot.eval(1) and diff_bot.eval(0)
    assert diff_bot.degree()-diff_top.degree() >= 3
    for point, order in [(1,3),(0,2)]:
        assert diff_top.rem(s.Poly((z-point)**order,z)).is_zero
    print("poles, infinity and finite jets passed at order", m)

# Restrictions of 1,z,... to the circle. Derivatives in the angular
# variable are i*z*d/dz. Omit the nonzero common row factor i^l.
for points in ([1,-1], [1,s.I,-1,-s.I]):
    size = 3*len(points)
    mat = s.Matrix([[j**l*q**j for j in range(size)]
                    for q in points for l in range(3)])
    assert mat.det() != 0
    print(size, "independent interpolation data")
