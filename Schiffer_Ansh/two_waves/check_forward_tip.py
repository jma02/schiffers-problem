"""Finite checks for quantitative-forward-tip.md. Run with Python and SymPy."""
from functools import lru_cache
from math import factorial, log
from sympy import I, Poly, Rational, diff, expand, gcd, symbols

u, s = symbols("u s")


def hermite(j):
    return sum(factorial(j) // (factorial(j - 2*b)*factorial(b)*2**b)
               * (I*s)**b * u**(j-2*b) for b in range(j//2 + 1))


for j in range(2, 36):
    f = hermite(j)
    assert expand(diff(f, u) - j*hermite(j-1)) == 0
    assert expand(diff(f, u, 2) + 2*I*diff(f, s)) == 0
    assert expand(f - u*hermite(j-1) - I*s*(j-1)*hermite(j-2)) == 0
    p = Poly(f.subs(s, 1), u, extension=I)
    q = Poly(f.subs(s, -1), u, extension=I)
    assert gcd(p, p.diff()).degree() == 0
    assert gcd(p, q).degree() == j % 2
print("Hermite recurrence, PDE, simplicity and reflected common degree through 35")


def jet(a, b, T, direction):
    # T=25. Rational unit directions with transverse parameter r.
    r = direction
    vertical = (1-r*r)/(1+r*r)
    transverse = 2*r/(1+r*r)
    return (5*I*transverse)**a * (I*T*(vertical-1))**b


for r in (Rational(1, 3), Rational(-1, 7), Rational(4)):
    T = 25
    cutoff = 18

    @lru_cache(None)
    def paths(a, b):
        if b == 0 or a+2*b > cutoff:
            return {(a, b, 0): 1}
        out = dict(paths(a+2, b-1))
        for (x, y, q), count in paths(a, b+1).items():
            key = x, y, q+1
            out[key] = out.get(key, 0) + count
        return out

    for j in range(cutoff+1):
        for b in range(j//2+1):
            a = j-2*b
            recovered = 0
            for (x, y, q), count in paths(a, b).items():
                steps = b + 2*q - y
                assert x + 2*y == j + 2*q
                assert y == 0 or cutoff < x+2*y <= cutoff+2
                if q == 0:
                    assert (x, y, count) == (j, 0, 1)
                recovered += count*(I/2)**steps*jet(x, y, T, r)/T**q
            assert expand(recovered - jet(a, b, T, r)) == 0
print("Exact scaled Helmholtz paths including terminal errors through weight 18")


def check_envelope(N, intercepts):
    gap = log(100)
    right = -20*log(N)
    left = right - 8*N*gap
    # Grid spacing 3 gaps. Each breakpoint invalidates at most one point.
    for index in range(1, 2*N+1):
        x = left + index*3*gap
        lines = {j: c+j*x for j, c in intercepts.items()}
        m = max(lines, key=lines.get)
        if all(lines[m]-lines[j] >= gap*abs(m-j) for j in lines):
            return m
    raise AssertionError("no dominant coefficient")


for N in (4, 12, 40, 100):
    for entries in ({j: (j%11)**3-17*j for j in range(2, 2*N+1)},
                    {j: 30*N*j - 7*j*j for j in range(2, 2*N+1)},
                    {2: -10*N, 2*N: 100*N*N}, {N: 3}):
        check_envelope(N, entries)
print("Dominant line found for all 16 envelope tests")

# At s=0 a conjugate pair can have just one DISTINCT common root.
# The monic common factor has degree two even on that slice.
for m in (2, 4, 6):
    f = (u**m+s)*(u+I)
    g = (u**m+s)*(u-I)
    for z in (0, 1, -1):
        assert gcd(Poly(f.subs(s,z), u), Poly(g.subs(s,z), u)).degree() == m
print("Common degree counts multiplicity at a horizontal tip")
