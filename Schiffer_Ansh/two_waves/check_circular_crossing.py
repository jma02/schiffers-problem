"""Integer certificate for circular-arcs-at-a-crossing.md (Python >=3.8).

Lists of coefficients are in ascending powers. The zero polynomial is [].
Only Python's standard library is used. No approximate roots are taken.
"""
from collections import defaultdict
from math import comb, isqrt, prod


def require(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def order(a, d, p):
    return (pow(a, d, p) == 1 and
            all(pow(a, i, p) != 1 for i in range(1, d)))


def prime(p):
    require(p > 1 and all(p % i for i in range(2, isqrt(p)+1)))


def trim(A, p):
    B = [x % p for x in A]
    while B and not B[-1]:
        B.pop()
    return B


def gcd(A, B, p):
    A, B = trim(A, p), trim(B, p)
    while B:
        while len(A) >= len(B):
            u = A[-1]*pow(B[-1], -1, p) % p
            shift = len(A)-len(B)
            for i, v in enumerate(B):
                A[shift+i] -= u*v
            A = trim(A, p)
        A, B = B, A
    return [(v*pow(A[-1], -1, p)) % p for v in A]


def defect(q, m, n, x, w, p):
    """Scaled m-th trace test as a polynomial in s, w denotes omega."""
    require(n > 0 and n % q == 0 and m in (q, 2*q))
    levels = [defaultdict(int) for _ in range(m+1)]
    # At offset d, (h,a) denotes w1^h w2^(n+d-h) s^a in the chart.
    levels[0][n, 0], levels[0][0, 0] = 1, -1
    for d, row in enumerate(levels):
        if d:
            total, diff = defaultdict(int), defaultdict(int)
            for (h, a), value in row.items():
                total[a] += value
                diff[a] += value*(pow(w, n+d-h, p)-1)
            if d == m:
                require(all(a <= (m-1)//2 or v % p == 0
                            for a, v in diff.items()))
                # Divide by s. The extra factor x is kept throughout.
                return [diff[a] % p for a in range(1, (m+1)//2)]
            for a, value in total.items():
                if d % q:
                    sec = diff[a]*pow(pow(w, d, p)-1, -1, p) % p
                else:
                    sec = value*pow(2, -1, p) % p
                row[n+d, a] += sec-value
                row[0, a] -= sec
        for (h, a), value in row.items():
            if not value % p:
                continue
            for j in range(1, m-d):
                tmp = value*pow(x, j, p)*j*pow(h+j, -1, p) % p
                for l in range(1, m-d-j+1):
                    c = tmp*l*pow(n+d-h+l, -1, p) % p
                    levels[d+j+l][h+j, a+1] += c
    raise ArithmeticError


def samples(q, p):
    # Small positive multiples with all n+j invertible, distinct X.
    chosen, seen = [], set()
    for n in range(q, q*p, q):
        r = n*(n+2*q) % p
        if 0 < n % p < p-2*q and r not in seen:
            seen.add(r)
            chosen.append(n)
            if len(chosen) == q-1:
                return chosen
    raise ArithmeticError


def interpolate(q, x, w, p, N):
    """A[i][a] multiplies X^i s^a after clearing the second denominator."""
    m = 2*q
    A = [[0]*(q-1) for _ in range(q-1)]
    for n in N:
        u = n*(n+m) % p
        basis = [1]
        for j in N:
            if n != j:
                v = j*(j+m) % p
                z = pow(u-v, -1, p)
                basis = [z*(b-v*c) % p
                         for b, c in zip([0]+basis, basis+[0])]
        row = defect(q, m, n, x, w, p)
        scale = prod(u+j*(m-j) for j in range(1, q))*pow(n, -1, p)
        for i, b in enumerate(basis):
            for a, c in enumerate(row):
                A[i][a] = (A[i][a] + b*c*scale) % p
    return A


def multisets(q, p, A, h, common):
    """All possible h-tuples in sorted order, including repetitions.

    common is a polynomial in s which must vanish. [] allows every s.
    The gcd is computed over F_p, permitting roots in its algebraic closure.
    """
    roots = sorted({n*(n+2*q) % p for n in range(p)})
    tests = {}
    for r in roots:
        for j in range(h):
            # Coefficient of Z^j in P(r+Z,s).
            tests[r, j] = [sum(A[i][a]*comb(i, j)*pow(r, i-j, p)
                               for i in range(j, q-1)) % p
                           for a in range(q-1)]
    stack = [((), common, 0)]
    answers = set()
    while stack:
        picked, G, first = stack.pop()
        if len(picked) == h:
            answers.add(picked)
            continue
        for idx in range(first, len(roots)):
            r = roots[idx]
            H = gcd(G, tests[r, picked.count(r)], p)
            if len(H) != 1:
                stack.append((picked+(r,), H, idx))
    return answers


def first(q, p, w, h):
    prime(p)
    require(order(w, q, p) and (q-2)*(pow(w, 1-q, p)-1) % p != 0)
    N = samples(q, p)
    roots = [x for x in range(1, p) if sum(
        (2*j-q)*(pow(w, -j, p)-1)*pow(x, j-1, p)
        for j in range(1, q)) % p == 0]
    require(len(roots) == q-2)
    other = [x for x in roots if not (x*x % p == w and pow(x, q, p) == p-1)]
    require(len(other) == q-2-(2 if q % 2 == 0 else 1))
    for x in other:
        rows = [defect(q, q, n, x, w, p) for n in N[:(q-1)//2]]
        require(any(row[-1] for row in rows))
        common = []
        for row in rows:
            common = gcd(common, row, p)
        if len(common) != 1:
            require(q in (5, 6))
            A = interpolate(q, x, w, p, N)
            require(not multisets(q, p, A, h, common))
    return other


def second(q, p, xs, h):
    prime(p)
    N = samples(q, p)
    options = None
    lengths = []
    for x in xs:
        require(order(x, 2*q, p))
        w = x*x % p
        A = interpolate(q, x, w, p, N)
        require(A[0][-1] and all(not row[-1] for row in A[1:]))
        possible = multisets(q, p, A, h, [])
        options = possible if options is None else options & possible
        lengths.append(len(possible))
    require(options == set())
    return lengths


# q, first prime, image of omega, second prime, images of x
CASES = [
    (3, 19, 7, 13, (4,)),
    (4, 41, 32, 17, (8,)),
    (5, 41, 10, 31, (27, 15)),
    (6, 61, 48, 37, (8, 29)),
    (7, 127, 8, 29, (4, 5)),
    (8, 193, 43, 97, (8, 12)),
    (9, 181, 43, 37, (3, 4)),
    (10, 521, 125, 41, (2, 5, 8)),
]

if __name__ == "__main__":
    for q, p, w, l, xs in CASES:
        h = max(2, (q-1)//2)
        other = first(q, p, w, h)
        lengths = second(q, l, xs, 2)
        print("q", q, "h", h, "excluded", other,
              "multiset counts", lengths, "intersection empty")
