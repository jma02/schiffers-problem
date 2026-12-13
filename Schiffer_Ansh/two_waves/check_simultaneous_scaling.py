"""Exact algebra checks for simultaneous-edges-without-an-inner-bound.md."""
from fractions import Fraction as F
from itertools import product


def limiting_rows():
    count = 0
    for a, b, r, s, sign in product(range(1, 6), range(1, 6),
                                      range(1, 4), range(4, 7), (-1, 1)):
        # lambda = a/b and t = u**b avoid rounding noninteger powers.
        u = F(3, 4)
        t, Q = u**b, u**a
        dq = F(a, b)*Q/t
        p, gap = F(5, 7), F(sign*9, 4)
        rows = []
        for j, c in ((r, F(5, 3)), (s, F(-6, 11))):
            n, m = j*a, j*b
            assert Q**m == t**n
            L = m*c*Q**(m-1)
            M = -gap*c*t**n
            R = n*c*t**(n-1)
            assert L*dq == R
            factor = c*t**n
            rows.append((L/factor, -p*M/factor, R/factor))
        (l1, m1, b1), (l2, m2, b2) = rows
        det = l1*m2-l2*m1
        assert det == (r-s)*b*p*gap/Q != 0
        assert (b1*m2-b2*m1)/det == dq
        assert (l1*b2-l2*b1)/det == 0
        count += 1
    print(count, "scaled differential systems passed")


def area():
    # Squared speeds of the composition, times the area density of starts.
    # Derivative norms of Y at start and lifted point, and of g at lifted point.
    for a, b, c in product(range(1, 9), repeat=3):
        speed = F(c, b)
        area_change = F(a, b)**2
        assert speed**2*a*a == c*c*area_change
    # Area coefficients of the outer series (up to pi), n_j = 2**(2**j).
    for j in range(1, 9):
        n = 2**(2**j)
        assert F(n*n, n**3) == F(1, n)
        assert F(1, 2**(2**(j-1))) <= F(1, 2**j)
    print("Lifted area factor and summable example coefficients passed")


if __name__ == "__main__":
    limiting_rows()
    area()
