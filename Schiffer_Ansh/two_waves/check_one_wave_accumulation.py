"""Exact two-row checks for one-wave-with-short-dense-analytic-arcs.md."""
import sympy as s

h1, h2, j = s.symbols("h1 h2 j", positive=True)
p, b, bstar, t, U = s.symbols("p b bstar t U", nonzero=True)
moment = 1/(j+h2) - 1/(j+h1)
invert = (j+h1)*(j+h2)/(h1-h2)
assert s.cancel(moment*invert-1) == 0
L = p*t + p**2*b**2/2 - p*t/U
mat = s.Matrix([[p*b, -p*bstar], [L, p]]) * (moment*invert)
target = p**2*b*(1+p*b*bstar/2)
assert s.cancel(mat.det().subs(U, 1) - target) == 0
print("Two-row multiplier and determinant at U=1 verified.")

# If U merely equals 1 to finite order, the unsmoothed term persists.
x, a = s.symbols("x a")
for order in range(1, 9):
    local = (h2-h1)*(1-1/(1+a*x**order))/x
    assert s.cancel(local/x**(order-1)).subs(x,0).expand() == (a*(h2-h1)).expand()
print("Finite-order equality leaves a nonzero leading local term.")

# A bound on the weighted coefficients after the two derivatives.
for r in (2, 3, 5, 8, 13):
    for l in range(7):
        for m in (0, 1, 10, 100, 10000):
            ratio = s.Rational((m+l+1)*(m+l+r), (m+1)*(m+2))
            assert ratio <= r*(l+1)**2
print("Degree-shift bounds checked for five different second orders.")
