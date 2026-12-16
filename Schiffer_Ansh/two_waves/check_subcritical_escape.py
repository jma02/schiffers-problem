"""Exact symbolic checks for subcritical-escape-of-two-zero-curves.md.

Run with Python and SymPy. These tests check the algebra, independent of
the estimates and continuation assumptions in the proof.
"""
import sympy as sy

z, b, db, dB = sy.symbols("z b db dB")
order = 7


def J(f):
    prim = sy.integrate(f, z)
    return (prim - prim.subs(z, b)).expand()


def D(f):
    return z * f.diff(z)


def powers(f):
    out = [f]
    for j in range(order + 1):
        out.append(J(out[-1]))
    return out


# F = exp(B J_b) H. Check the evolution by differentiating this expression
# directly and comparing coefficients of B, with b' and B' independent.
# exp(B J_b) Psi_b(B) = integral from 0 to 1 of exp(v B J_b)1 dv.
ones = powers(sy.S.One)
for degree in (0, 1, 4, 8):
    f = z**degree
    P = powers(f)
    for j in range(order + 1):
        # The expressions below are j! times [B^j] of each side of (4).
        lhs = -degree * P[j] + db * P[j].diff(b) + dB * P[j + 1]
        rhs = -D(P[j]) + dB * P[j + 1] + j * P[j]
        if j:
            lhs -= (b - db) * ones[j - 1] * b**degree
        assert (lhs - rhs).expand() == 0
print("Moving base and elimination of B' through degree", order)

w = sy.Symbol("w")
for j in range(1, 45):
    poly = w**(j + 1) - 1
    integral = lambda f: sy.integrate(f, (z, 1, w))
    assert sy.rem(w * integral(z**j).diff(w) - 1, poly, w) == 0
    assert sy.rem(integral((z**(j+1) - 1)/(j+1)) + (w-1)/(j+2), poly, w) == 0
    assert sy.rem(integral(z**(j+1)) - (w-1)/(j+2), poly, w) == 0
print("Root identities for degrees 1 through 44")

n, m, lam = sy.symbols("n m lam")
Delta = 1/(n + 2) - 1/(m + 2)
M = sy.diag(n, m) - sy.Matrix([[1, -1], [1, -1]])/Delta
assert sy.factor((lam * sy.eye(2) - M).det() - (lam+2)*(lam-n-m-2)) == 0
assert sy.factor((-sy.eye(2) - M).det()) == -m - n - 3
print("Eigenvalues -2 and n+m+2. No resonance at -1.")

# The strict inequality on the product matters for the leading equation.
# For Z = B/t, U(X,Z) = sum (X Z)^j/(j!)^2 solves U_XZ = U.
# Check the univariate equation for the polynomial truncation.
N = 18
P = sum(z**j/sy.factorial(j)**2 for j in range(N+1))
assert (sy.diff(z * P.diff(z), z) - P + z**N/sy.factorial(N)**2).expand() == 0
print("Scaling model U_XZ = U checked through degree", N-1)
