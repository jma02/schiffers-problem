"""Exact finite checks for the reflection-symmetric construction.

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


def trace(mu, eta, p, n, d, m, tau):
    # v is the formal conjugate of w. The seed is 2i times sin(n theta).
    # First derivatives at the identity enter in both coordinate factors.
    z = eta*eta % p
    sign = -pow(z, n, p) % p
    rows = [[defaultdict(int), defaultdict(int)] for _ in range(m+1)]
    rows[0][0][n], rows[0][0][0] = 1, -1
    for l, row in enumerate(rows):
        N = n+l
        for degree in (0, 1):
            r = row[degree]
            first = sum(r.values()) % p
            second = sum(c*pow(z, 2*a-N, p) for a, c in r.items()) % p
            assert second == sign*first % p
            if degree == 1 and l == m:
                return (second-pow(z, N, p)*first) % p
            factor = sign*pow(z, N, p) % p
            if l % mu:
                add = -first*pow(1+factor, -1, p) % p
                r[N] += add
                r[0] += factor*add % p
                assert sum(r.values()) % p == 0
            else:
                assert factor == p-1 and first == second == 0
            for a, c in r.items():
                b = N-a
                if l+2 <= m:
                    rows[l+2][degree][a+1] += (
                        c*tau*pow((a+1)*(b+1), -1, p)) % p
                if degree == 0 and l+d+2 <= m:
                    for j, k, phase in ((d+1, 1, -d), (1, d+1, d)):
                        rows[l+d+2][1][a+j] += (
                            c*tau*j*k*pow(eta, phase, p)
                            * pow((a+j)*(b+k), -1, p)) % p
    raise AssertionError


def predicted(eta, p, n, d, m, tau):
    if (m-d) % 2:
        return 0
    value = 2*n*pow(eta, 2*n, p)*(pow(eta, d, p)-pow(eta, -d, p))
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
    count = blocks = minors = 0
    for q in (5, 6, 7, 8, 9, 11, 12):
        p, root = modulus(2*q)
        for numerator in range(1, q):
            if gcd(numerator, q) != 1:
                continue
            eta = pow(root, numerator, p)
            mu = q if numerator % 2 == 0 else 2*q
            L = (mu-1)//2
            tau = -2
            for multiple in (1, 2):
                m = multiple*mu
                matrix = []
                for j in range(1, L+1):
                    n = j*q
                    row = []
                    for i in range(1, L+1):
                        d = m-2*i
                        a = trace(mu, eta, p, n, d, m, tau)
                        b = predicted(eta, p, n, d, m, tau)
                        assert a == b, (q, numerator, n, d, m, a, b)
                        row.append(a)
                        count += 1
                    matrix.append(row)
                for b in range(1, L+1):
                    assert rank([r[:b] for r in matrix[-b:]], p) == b
                    minors += 1
                blocks += 1
    print(count, "coefficient identities,", blocks, "blocks,", minors, "minors")


def directions():
    # On a regular octagon the reflection acts by j -> -j.
    p, root = modulus(4)
    for pair, expected in [((0, 4), (4, 0)), ((0, 1), (4, 2)),
                           ((1, 7), (2, 2)), ((1, 5), (4, 4)),
                           ((2, 6), (2, 2)), ((1, 3), (4, 4))]:
        orbits = {frozenset((j, (-j) % 8)) for j in pair}
        support = sorted(set().union(*orbits))
        vandermonde = [[pow(root, j*l, p) for j in support] for l in range(-2, 3)]
        assert rank(vandermonde, p) == len(support)
        assert (2*len(orbits), 2*sum(len(o) == 2 for o in orbits)) == expected
    print("Six direction pairs and their Vandermonde ranks checked")


if __name__ == "__main__":
    directions()
    checks()
