"""Algebra checks for one-wave-pairing-of-all-ends.md (requires SymPy)."""
from fractions import Fraction as Q
from math import factorial
import sympy as sp


def verify_shift():
    # In the paper S is large, h = 1/S. This works in the formal polynomial
    # ring where alpha**2 = -p. No oscillatory integral is evaluated numerically.
    h, x, y, a, v, c, b, C = sp.symbols("h x y a v c b C", nonzero=True)
    p = -(a**2)

    def truncated(f):
        return sp.series(f, h, 0, 4).removeO().expand()

    inv = h / (1 - c*h)
    inv_before = h / (1 - (c + y)*h)
    u = 1/h + x - b
    diff = v * (inv - inv_before)
    derivative = -v * inv_before**2
    # Differentiate the defining Bessel series. Terms m >= 3 contribute
    # order h^4 or higher after multiplying by derivative.
    dJ = sum((-p)**m * (u*diff)**(m-1) / factorial(m-1)**2
             for m in range(1, 3))
    normalized = 1 + a*v*h
    polynomial = sp.Poly(truncated(dJ * derivative * normalized), y)
    integrated = sp.expand(sum(coef * factorial(m) / a**(m+1)
                               for (m,), coef in polynomial.terms()))
    expected = -a*v*h**2 - (2*a*v*c + 2*v)*h**3
    assert sp.simplify(integrated - expected) == 0

    # Independent check using the pulled-back mixed Helmholtz equation.
    W = 1 + x*integrated
    Yprime = -v*inv**2
    Wx = sp.diff(W, x)
    residual = (-h**2*sp.diff(Wx, h) - sp.diff(Wx, x)
                + a*(1+Yprime)*Wx + p*Yprime*W)
    assert sp.simplify(truncated(residual)) == 0
    displacement = -C + v*C*h**2 + (2*v*c + 2*v/a)*C*h**3
    root_residual = sp.exp(a*(displacement + C)) - W.subs(x, displacement)
    assert sp.simplify(truncated(root_residual)) == 0
    odd = (displacement - displacement.subs(a, -a)).expand()
    assert sp.simplify(odd - 4*v*C*h**3/a) == 0


def cost(t):
    return (t + 1)**2 // 4


def verify_counts():
    for t in range(1000):
        assert cost(t) == sum(t-2*j for j in range((t+1)//2))
    # Rational perturbations preserving both uniform marginals.
    cases = 0
    for n1 in range(2, 15, 2):
        for n2 in range(2, 15, 2):
            N = n1*n2
            uniform = Q(1, N)
            assert N*uniform**2 == Q(1, N)
            for denominator in (1, 2, 5, 13):
                probs = [uniform] * N
                for i in (0, 1):
                    for j in (0, 1):
                        probs[n2*i+j] += (-1)**(i+j)*uniform/denominator
                assert sum(probs) == 1 and min(probs) >= 0
                norm2 = sum(p*p for p in probs)
                assert norm2 > uniform
                # Choose a rational scale strictly between the two thresholds.
                scale = 2/norm2 + (N - 1/norm2)/2
                while scale**2 * norm2 >= 4*N:
                    scale = (scale + 2/norm2)/2
                assert scale * norm2 > 2
                g1, g2 = 1 + n1, 1 + n2  # covers of a genus-three double
                L = 2
                while True:
                    orders = [int(L*scale*p) for p in probs]
                    if (sum(p*t for p, t in zip(probs, orders)) > 2*L
                            and sum(map(cost, orders))
                            < (n1*L+1-g1)*(n2*L+1-g2)):
                        break
                    L *= 2
                    assert L < 10**9
                cases += 1
    return cases


if __name__ == "__main__":
    verify_shift()
    cases = verify_counts()
    print("Period coefficient checked by the kernel and PDE.")
    print("1000 jet orders and", cases, "nonuniform pairing arrays checked.")
