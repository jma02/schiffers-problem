"""Exact rational identities for flat-sixty-degree-crossing.md. Requires SymPy."""
from functools import lru_cache
from sympy import cancel, factor, factorial, rf, symbols, together

n, s = symbols("n s")


def check(expr):
    assert cancel(together(expr)) == 0


def P(i, d, L):
    return rf(L, i) / (factorial(i) * rf(d + 1, i) * rf(d + L + i, i))


# The coefficient of r^(n+s+2h), after removing tau^h.
for h in range(4):
    check(sum(P(i, n, s) / (factorial(h-i)*rf(n+s+2*i+1, h-i))
              for i in range(h+1)) - 1 / (factorial(h)*rf(n+1, h)))


def W(h, a, b):
    # s+h=0 mod 3, r=s+2a, t=s+2b.
    r, t, p = s+2*a, s+2*b, h-a-b
    return sum((0, 1, -1)[(-h+2*a+2*i) % 3] * (n+r+2*i)
               * P(i, n, r) * P(p-i, n+r+2*i, t) for i in range(p+1))


@lru_cache(None)
def R(h, a, b):
    return factor(W(h, a, b) + (W(h, b, a) if a != b else 0))


def D(i):
    return (n+i)*(n+M-i)


M = 2*s+2
check(R(1, 0, 0) - 2*s*(s+1)/D(1))
check(R(1, 0, 1) - 2)

M = 2*s+4
X = n*(n+M)
A = 2*(s+1)*X+2*s**3+11*s**2+13*s+6
B = (s+2)*X+s**3+6*s**2+10*s+6
check(R(2, 0, 0) + s*(s+1)*A/(D(1)*D(2)*D(s+1)))
check(R(2, 0, 1) + 2*(s+2)*B/(D(1)*D(s+1)))
check(R(2, 0, 2) + 4)
check(R(2, 1, 1))
check(A.subs(n, -2) - (s-1)*(s+2)*(2*s+1))

M = 2*s+6
A = s/((s+3)*(2*s+3))
B = s/(3*(s+3))
check(R(3, 0, 3))
check(R(3, 1, 2)-2)
# Partial fractions, with columns for 1, x, y, x^2.
rows = {
    1: (s*(s**3+5*s**2+5*s-1)/((s+3)*(s+4)*(2*s+3)),
        (s**3+7*s**2+10*s-4)/(s+4), -2*(s+1)*(s+2), 2*(s+2)*(s+3)),
    2: (-(s+1)*(s+2)*A, -(s+1)*(s+2), 0, 0),
    s+1: (s*(s+1)/(3*(s+3)*(s+4)), 2*(s+2)/(s+4), 4, 0),
    s+2: (2*B, 2, 0, 0),
}
for col, (a, b) in enumerate(((0, 0), (0, 1), (0, 2), (1, 1))):
    check(R(3, a, b) - sum(row[col]/D(i) for i, row in rows.items()))

u, v, w, z = (i*(M-i) for i in rows)
bound = 3*(s+1)/((s-1)*(2*s+3))
check((z-u)*(z-w)/((v-u)*(w-v)) - bound)
lower = -s*(s+1)/((s+3)*(2*s**2+5*s-1))
check(-(s+1)*(s+2)*(lower+A) - 2*(lower+B)*bound)
check(rows[s+1][0]+rows[s+1][1]*lower
      - s*(s+1)*(2*s**2-s-13)/(3*(s+3)*(s+4)*(2*s**2+5*s-1)))
print("All radial, quadratic and sign identities verified symbolically.")
