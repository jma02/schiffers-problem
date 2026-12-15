"""Symbolic checks for two-more-coefficients-at-a-smooth-wall.md (SymPy)."""
import sympy as s

d, h1, h2, h3, c, x, a, r, k, k1, k2, k3 = s.symbols(
    "d h1 h2 h3 c x a r k k1 k2 k3"
)


def T(h, shift=0):
    """Multiplier of the radial integral on a power of order d+shift."""
    return 1/(d+shift+h)


def row(h, quadratic):
    # Coefficients after dividing by x*(h1-h); eta is a monomial.
    return ((quadratic-k1)/(h1-h),
            c*(T(h)-T(h1))/(h1-h))


b2, u2 = row(h2, k2)
b3, u3 = row(h3, k3)
assert s.cancel((1+(h2-h3)*T(h3))*u2-u3) == 0
after_division = (1+(h2-h3)*T(h3, 1))*b2-b3
assert s.cancel(s.limit(after_division, d, s.oo)-(b2-b3)) == 0
assert s.cancel((b2-b3).subs({k1: r+a*h1, k2: r+a*h2, k3: r+a*h3})) == 0
print("Cancellation before division, shifted degree, and affine case verified.")

# The chart changes the quadratic coefficients by a common constant.
z = x + a*x**2 + r*x**3
K1 = k + c*z + k1*z**2
K2 = k + c*z + k2*z**2
assert s.expand(K1).coeff(x, 2) == k1 + a*c
for gap in range(1, 7):
    # Weight from the higher row starts at x**gap.
    ratio = (K1 + x**gap*(r+a*x)*K2)/(1+x**gap*(r+a*x))
    assert s.expand(s.cancel((ratio-K1)/x**(2+gap)).subs(x, 0) - r*(k2-k1)) == 0
print("Six order gaps and the coordinate change verified.")

# Linearization of the graph equation: test both signs of e.
t, w, y = s.symbols("t w y")
for N, m, h in [(1, 1, 3), (2, 2, 4), (3, 2, 4), (2, 3, 1)]:
    e = N*m-h
    base = z**N*(1+c*z)
    trial = base + s.diff(t**N*(1+c*t), t).subs(t, z)*z**(-e)*y
    V = w**m - (t**N*(1+c*t))**m
    change = -s.diff(V.subs({t: z, w: trial}), y).subs(y, 0)
    predicted = z**(-e)*s.diff(V, t).subs({t: z, w: base})
    assert s.simplify(change-predicted) == 0
print("Trial displacement sign and normalization checked for four triples.")
