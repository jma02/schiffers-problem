"""Exact finite checks for the prescribed-order construction.

Arithmetic is in prime fields to test the linearization independently
of the radial formula.  No discretized scattering data are used.
"""
from collections import defaultdict
from math import gcd, isqrt


def modulus(q):
    step = 2*q
    p = 1 + ((2000//step)+1)*step
    while any(p % i == 0 for i in range(2, isqrt(p)+1)):
        p += step
    for t in range(2, p):
        z = pow(t, (p-1)//step, p)
        if all(pow(z, j, p) != 1 for j in range(1, step)):
            return p, z
    raise AssertionError


def trace(q, z, p, n, d, m, tau):
    # Leading w^n-v^n, F(w)=w+eps*w^(d+1) with real eps.
    # Keep the constant and linear coefficients separately.
    rows = [[defaultdict(int), defaultdict(int)] for _ in range(m+1)]
    rows[0][0][n], rows[0][0][0] = 1, -1
    for l, row in enumerate(rows):
        for degree in (0, 1):
            r = row[degree]
            N = n+l
            assert sum(r.values()) % p == 0
            val = sum(c*pow(z, 2*a-N, p) for a, c in r.items()) % p
            if degree == 1 and l == m:
                return val
            if l % q:
                add = -val*pow(pow(z, N, p)-pow(z, -N, p), -1, p) % p
                r[N] += add
                r[0] -= add
            else:
                assert val == 0
            for a, c in r.items():
                b = N-a
                if l+2 <= m:
                    rows[l+2][degree][a+1] += (
                        c*tau*pow((a+1)*(b+1), -1, p)) % p
                if degree == 0 and l+d+2 <= m:
                    for j, k in ((d+1, 1), (1, d+1)):
                        rows[l+d+2][1][a+j] += (
                            c*tau*j*k*pow((a+j)*(b+k), -1, p)) % p
    raise AssertionError


def predicted(z, p, n, d, m, tau):
    if (m-d) % 2:
        return 0
    value = n*pow(z, n, p)*(pow(z, d, p)-pow(z, -d, p))
    for j in range(1, (m-d)//2+1):
        value *= tau*(d+j-1)*pow(j*(n+j)*(n+m-j), -1, p)
        value %= p
    return value % p


def rank(matrix, p):
    a = [list(row) for row in matrix]
    r = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][col] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][col], -1, p)
        for i in range(r+1, len(a)):
            mult = a[i][col]*inv % p
            a[i] = [(v-mult*w) % p for v, w in zip(a[i], a[r])]
        r += 1
    return r


def checks():
    count = blocks = 0
    for q in (5, 6, 7, 9, 10, 11, 12, 13, 16, 21):
        p, root = modulus(q)
        L = (q-1)//2
        for numerator in range(1, q):
            if gcd(numerator, q) != 1:
                continue
            z = pow(root, numerator, p)
            tau = -2
            for multiple in (1, 2, 3):
                m = multiple*q
                matrix = []
                for j in range(1, L+1):
                    n = (2*j-1)*q
                    row = []
                    for i in range(1, L+1):
                        d = m-2*i
                        a = trace(q, z, p, n, d, m, tau)
                        b = predicted(z, p, n, d, m, tau)
                        assert a == b, (q, numerator, n, d, m, a, b)
                        row.append(a)
                        count += 1
                    matrix.append(row)
                assert rank(matrix, p) == L
                blocks += 1
    print(count, "linearized trace identities and", blocks, "invertible blocks")


if __name__ == "__main__":
    checks()
