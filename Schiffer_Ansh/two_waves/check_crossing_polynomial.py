"""Exact finite-field checks of the two-ray calculation, Python 3.8+.

The two formal slots for conjugate coefficients are independent unless a
specific example is set. This script tests the recurrence, not convergence.
"""
from math import gcd, isqrt
from collections import defaultdict

P, G = 110881, 69
assert all(P % n for n in range(2, isqrt(P)+1))
assert all(pow(G, (P-1)//f, P) != 1 for f in (2, 3, 5, 7, 11))


def trace(q, m, n, p, mode, tau=-1):
    assert (P-1) % (4*q) == m % q == n % q == 0
    h = pow(G, p*((P-1)//(4*q)), P)
    omega = pow(h, 4, P)
    a, b = {1: 1}, {1: 1}
    for j in range(2, m):
        if mode == "circles":
            a[j], b[j] = j*pow(h, j-1, P), j*pow(h, 1-j, P)
        elif mode == "late":
            if j == m-q+1:
                a[j], b[j] = 7, 3
        else:
            a[j], b[j] = j*j+3*j, j**3+7
    terms = [defaultdict(int) for _ in range(m+1)]
    terms[0][n], terms[0][0] = 1, -1
    for d in range(m+1):
        if d:
            total = sum(terms[d].values()) % P
            mismatch = sum(z*(pow(omega, n+d-x, P)-1)
                           for x, z in terms[d].items()) % P
            if d == m:
                return mismatch
            if d % q:
                second = mismatch * pow(pow(omega, d, P)-1, -1, P) % P
            else:
                assert mismatch == 0, (q, d, n, mode, mismatch)
                second = total * pow(2, -1, P) % P
            terms[d][n+d] += second-total
            terms[d][0] -= second
        for x, z in terms[d].items():
            if z % P == 0:
                continue
            for j, aj in a.items():
                if d+j >= m:
                    continue
                for l, bl in b.items():
                    if d+j+l > m:
                        continue
                    inv = pow((x+j)*(n+d-x+l), -1, P)
                    terms[d+j+l][x+j] += z*aj*bl*tau*inv % P
    raise AssertionError


def interpolate(points, x):
    value = 0
    for u, v in points:
        c = v
        for w, _ in points:
            if w != u:
                c = c*(x-w)*pow(u-w, -1, P) % P
        value += c
    return value % P


def verify(q, m, p, mode):
    poles = [j for j in range(1, (m+1)//2) if j % q]
    points = []
    for s in range(1, len(poles)+5):
        n = s*q
        h = -m-n
        e = trace(q, m, n, p, mode)
        assert (h*e-n*trace(q, m, h, p, mode)) % P == 0
        x = n*(n+m) % P
        value = e*pow(n, -1, P) % P
        for j in poles:
            value = value*(x+j*(m-j)) % P
        if len(points) == len(poles):
            assert value == interpolate(points, x)
        else:
            assert x not in dict(points)
            points.append((x, value))
    return len(poles)+4


if __name__ == "__main__":
    cases = [(q, q, p, "general") for q in range(2, 13)
             for p in range(1, q) if gcd(p, q) == 1]
    cases += [(q, 2*q, 1, "circles") for q in range(2, 9)]
    cases += [(q, 3*q, 1, "late") for q in range(2, 7)]
    print("Cases", len(cases), "paired orders",
          sum(verify(*case) for case in cases))
    for q in range(2, 11):
        m = q
        while sum(j % q != 0 for j in range(1, (m+1)//2)) < 4:
            m += q
        print("q =", q, "last forced step =", m-q)
