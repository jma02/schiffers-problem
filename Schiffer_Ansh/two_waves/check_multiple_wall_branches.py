"""Exact checks for two-branches-at-a-multiple-wall-contact.md (SymPy)."""
import sympy as s

X, m, l, z, u, v, t = s.symbols("X m l z u v t")


def Li(j):
    return (1-X)/((j+1)*(X+j))


M = m + l + 1
L = ((l-m)/((m+1)*(l+1))) * (1-X)*(X+M)/((X+m)*(X+l))
assert s.cancel(Li(m)-Li(l)-L) == 0
assert s.cancel((1/(m+1)-X/(X+m))/m-Li(m)) == 0
T = s.apart(1/L, X)
assert s.cancel(T*L-1) == 0
assert s.cancel(T - T.coeff(1/(X-1))/(X-1) - T.coeff(1/(X+M))/(X+M)).diff(X) == 0
print("Euler difference and inverse verified symbolically.")

# Use Z=t^j, f=v^d, p=c=1. Check every d-th root at once.
tests = 0
for d in range(2, 13):
    for j in range(1, 10):
        W1 = -s.integrate(j*u**(j-1)*(v**d-u**d), (u, 0, t))
        change = -z*s.integrate(W1, (v, t, z*t))/(d*t**d)
        expected = z*(z-1)*t**(j+1)*Li(d).subs({X: j})
        assert s.rem(s.cancel(change-expected), z**d-1, z) == 0
        tests += 1
print(tests, "integrated first variations checked modulo z^d - 1.")

# Coefficient in the two reference roots, and rigidity of equal sums.
b, y, w = s.symbols("b y w")
for n in range(2, 18):
    P = y + b*y**(n+2)
    S = sum(z**j for j in range(n+1))
    assert s.expand(z*P-P.subs(y, z*y)+b*z*(z-1)*S*y**(n+2)) == 0
    assert s.cancel(S-z**n*S.subs(z, 1/z)) == 0
assert s.factor((u*z-1)*(w-1)-(u*w-1)*(z-1)-(w-z)*(u-1)) == 0
print("Reference-root comparison and equal-sum test verified.")
