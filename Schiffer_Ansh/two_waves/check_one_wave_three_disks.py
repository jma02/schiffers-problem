"""Deterministic algebra checks for one-wave-three-or-more-disks.md.

Run with SymPy. These checks are not estimates of harmonic measure.
"""
from math import comb
import sympy as sp


def coefficients():
    a, b, alpha, z, c, p, q, P, Q, D, F, G = sp.symbols(
        "a b alpha z c p q P Q D F G", nonzero=True)
    # z = 1 / t_1. The Helmholtz coefficient is -alpha**2.
    second = z/(1+c*z+D*z**2+F*z**3+G*z**4)

    def correction(v, r, s, t):
        return (2*alpha*v*t+(alpha*r+2*v)*t**2
                + (alpha*s+2*r+v*(6+alpha**2*v)/alpha)*t**3)

    lhs = correction(a, p, P, z)-correction(b, q, Q, second)
    predicted = sp.series(lhs/alpha, z, 0, 4).removeO().expand()
    assert sp.simplify(predicted.coeff(z, 1) - 2*(a-b)) == 0
    second_order = predicted.coeff(z, 2)
    assert sp.simplify(second_order - (p-q+2*b*c+2*(a-b)/alpha)) == 0
    odd2 = second_order - second_order.subs(alpha, -alpha)
    assert sp.simplify(odd2 - 4*(a-b)/alpha) == 0
    third = predicted.coeff(z, 3).subs({b: a, D: 0})
    assert sp.simplify(third-(P-Q+2*c*q-2*a*c**2+2*(p-q+2*a*c)/alpha)) == 0
    assert sp.simplify(third-third.subs(alpha, -alpha)-4*(p-q+2*a*c)/alpha) == 0


def weighted_jets(n, h):
    # Number of imposed conditions per corner, summing the arithmetic
    # progressions for the powers of P rather than looping over those powers.
    total = 0
    for j in range(n):
        terms = max(0, (h-2*j+2*n)//(2*n+1))
        total += terms*(h-2*j)-(2*n+1)*terms*(terms-1)//2
    return total


def dimensions():
    for n in range(1, 20):
        for h in range(1, 60):
            direct = sum(max(0, h-2*j-(2*n+1)*l)
                         for j in range(n) for l in range(h))
            assert direct == weighted_jets(n, h)
    for genus in (2, 3, 4, 7, 19, 70, 119):
        for n in range(1, 201):
            # The perturbed order exceeds 2L while all four jet costs fit.
            L = 100*n*(genus+n+1)
            h = 2*L + L//(4*n)
            assert h > 2*L and n*h*h < 2*(2*n+1)*L*L
            dim = (2*L+1-genus)**2
            assert 4*weighted_jets(n, h) < dim
            # Use n for an example size of the finite exponential set as well.
            cost = 4*n*comb(6*L+2, 3)
            m = cost//dim + 1
            assert cost < (m+1)*dim


def division():
    a, y, s = sp.symbols("a y s")
    for n in range(1, 7):
        shifts = list(range(-1, n-1))
        poly = sp.prod(y+c*a**2 for c in shifts)
        for c in shifts:
            specialized = sp.Poly(poly.subs(y, -c*a**2+s*a**3), a)
            assert min(j for j, in specialized.monoms()) == 2*n+1
        f = (a + 2*y + 1)**8
        original, total, power = f, 0, 0
        while f != 0:
            f, rem = sp.div(f, poly, y)
            assert sp.degree(rem, y) < n
            total += rem*poly**power
            power += 1
        assert sp.expand(original-total) == 0


if __name__ == "__main__":
    coefficients()
    dimensions()
    division()
    print("Sign comparison through degree three verified.")
    print("1121 jet counts and 1400 dimension comparisons verified.")
    print("Monic division and the extra order verified for 1 through 6 shifts.")
