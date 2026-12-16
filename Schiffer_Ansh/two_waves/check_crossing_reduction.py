"""Exact checks for circular-crossings-by-reduction.md. Python >=3.8.

Use the adjacent check_circular_crossing.py for the trace recurrence,
second defect and univariate polynomial arithmetic. All lists of
coefficients are in ascending degree unless noted otherwise.
"""
from check_circular_crossing import (defect, prime, require, order, trim, gcd,
                                     interpolate, multisets, samples)
from itertools import combinations, combinations_with_replacement
from math import prod, comb, gcd as igcd


def lagrange(nodes, p):
    rows = []
    for v in nodes:
        row = [1]
        for u in nodes:
            if u != v:
                b = pow(v-u, -1, p)
                row = [(b*(l-u*r)) % p for l, r in zip([0]+row, row+[0])]
        rows.append(row)
    return rows


def table(q, w, p):
    # A[j][i][a] multiplies Z^j X^i s^a.
    d = (q-3)//2
    require(order(w, q, p))
    N, X = [], []
    for n in range(q, q*p, q):
        r = n*(n+q) % p
        if 0 < n % p <= p-q and r not in X:
            N.append(n)
            X.append(r)
            if len(N) == d+1:
                break
    # Divide by the symmetry factor before interpolating.
    G, Z = [], []
    for x in range(1, p):
        z = (x+w*pow(x, -1, p)) % p
        S = x+pow(w, (q+1)//2, p) if q % 2 else x*x-w
        if z not in Z and S % p != 0:
            G.append((x, pow(S*pow(x, d+1, p), -1, p)))
            Z.append(z)
            if len(G) == d+1:
                break
    require(len(N) == len(G) == d+1)
    A = [[[0]*(d+1) for _ in X] for _ in Z]
    for (x, factor), zrow in zip(G, lagrange(Z, p)):
        for n, r, xrow in zip(N, X, lagrange(X, p)):
            f = prod(r+j*(q-j) for j in range(1, d+2)) % p
            u = f * pow(n, -1, p)*factor % p
            row = defect(q, q, n, x, w, p)
            for j, b in enumerate(zrow):
                for i, c in enumerate(xrow):
                    bc = u*b*c % p
                    for a, y in enumerate(row):
                        A[j][i][a] = (A[j][i][a] + bc*y) % p
    require(all(not A[j][i][a] for j in range(d+1)
                for a in range(d+1) if j+a > d for i in range(d+1)))
    require(A[0][0][d] and all(not A[0][i][d] for i in range(1, d+1)))
    return A


def evaluated(A, r, l, p):
    d = len(A)-1
    return [[sum(comb(i, l)*pow(r, i-l, p)*row[i][a]
                 for i in range(l, d+1)) % p for a in range(d+1)]
            for row in A]


def resultant(f, g, p):
    # Degree d for both, including top zero coefficients of g. f has degree d.
    result = 1
    while True:
        old = len(g)-1
        g = trim(g, p)
        if not g:
            return 0
        m, n = len(f)-1, len(g)-1
        result = result*pow(f[-1], old-n, p) % p
        if n == 0:
            return result*pow(g[0], m, p) % p
        if m*n % 2:
            result = -result
        result = result*pow(g[-1], m-n+1, p) % p
        tmp = f[:]
        inv = pow(g[-1], -1, p)
        for j in range(m-n, -1, -1):
            v = (tmp[n+j]*inv) % p
            for i in range(n):
                tmp[i+j] -= v*g[i]
        f, g = g, tmp[:n]


def sylvester(f, g, p):
    """Direct determinant, independent of the Euclidean recursion."""
    d = len(f)-1
    M = [[0]*j + h[::-1] + [0]*(d-1-j)
         for h in (f,g) for j in range(d)]
    det = 1
    for i in range(2*d):
        r = next((r for r in range(i,2*d) if M[r][i]), None)
        if r is None:
            return 0
        if r != i:
            M[i], M[r] = M[r], M[i]
            det *= -1
        det = det*M[i][i] % p
        inv = pow(M[i][i], -1, p)
        for j in range(i+1,2*d):
            v = inv*M[j][i] % p
            for k in range(i, 2*d):
                M[j][k] = (M[j][k]-v*M[i][k]) % p
    return det


def cross_check(q, p, w, A):
    """Direct tests at different orders and chart parameters."""
    d = len(A)-1
    X = set()
    for n in range(q,q*p,q):
        if n % p == 0 or n % p > p-q:
            continue
        r = n*(n+q) % p
        if r in X:
            continue
        X.add(r)
        if len(X) <= d+1:
            continue
        for x in [1,p-1,p-2]:
            z = (x + w*pow(x,-1,p)) % p
            S = x+pow(w,(q+1)//2,p) if q%2 else x*x-w
            b = defect(q,q,n,x,w,p)
            g = prod(r+j*(q-j) for j in range(1,d+2))
            f = [sum(row[a]*pow(z,j,p) for j,row in enumerate(
                evaluated(A,r,0,p))) % p for a in range(d+1)]
            for i in range(d+1):
                require((b[i]*g-f[i]*n*S*pow(x,d+1,p)) % p == 0)
            for j in range(d+1):
                h = [(i*i+7*z+2*r+5) % p if i<=j else 0 for i in range(d+1)]
                require(resultant(f,h,p) == sylvester(f,h,p))
        if len(X) >= d+3:
            break
    require(len(X) >= d+2)


def boundary(q,p,w,A):
    d = len(A)-1
    roots = {}
    for j in range(2,d+2):
        r = -j*(q-j) % p
        row = evaluated(A,r,0,p)
        den = evaluated(A,r,1,p)[d][0]
        require(den and all(not row[d-i][0] for i in range(j-1)))
        B = -row[d-j+1][0]*pow(den,-1,p)%p
        C = -row[d-1][1]*pow(den,-1,p)%p
        roots[j] = (B,C)
    return roots



def possibles(q, p, w, triples=None):
    prime(p)
    A = table(q, w, p)
    if triples is None:
        cross_check(q,p,w,A)
    d = len(A)-1
    # Use the interpolation grid t=0,...,d*d, (Z:T)=(t:1).
    m = d*d
    require(m < p)
    R = sorted({i*(i+q) % p for i in range(p)})
    if triples is None:
        triples = combinations_with_replacement(R, 3)
    interp = lagrange(range(m+1), p)
    values, pairs = {}, {}

    def values_at(r, l):
        if (r,l) not in values:
            rows = evaluated(A, r, l, p)
            values[r,l] = [
                [sum(row[a]*pow(t, j, p) for j, row in enumerate(rows)) % p
                 for a in range(d+1)] for t in range(m+1)]
        return values[r,l]

    def pair(i, j, l=0):
        if not l and j < i:
            i,j = j,i
        key = i,j,l
        if key not in pairs:
            vals = [resultant(f,g,p) for f,g in
                    zip(values_at(i,0),values_at(j,l))]
            pairs[key] = trim([sum(a*col[k] for a,col in zip(vals,interp))
                               for k in range(m+1)],p)
        return pairs[key]

    def possible(*ps):
        if all(len(a) <= m for a in ps):
            return True
        G = []
        for f in ps:
            G = gcd(G, f, p)
            if len(G) == 1:
                return False
        return True

    # Hasse derivatives handle coincident residues of X.
    survivors = set()
    for i,j,k in triples:
        if i == k:
            ok = possible(pair(i,i,1),pair(i,i,2))
        elif i == j or j == k:
            b = k if i == j else i
            ok = possible(pair(j,j,1),pair(j,b),pair(b,j,1))
        else:
            ok = possible(pair(i,j),pair(i,k),pair(j,k))
        if ok:
            survivors.add((i,j,k))
    return survivors, A, pairs

def monomial(g):
    return bool(g) and not any(g[:-1])


def plane(u,v,p):
    # All F_p-rational lines in the span, in normalized coordinates.
    lines = set()
    for a in range(p+1):
        h = [(x+a*y)%p if a<p else y for x,y in zip(u,v)]
        lead = next((b for b in h if b),0)
        require(lead)
        lines.add(tuple(b*pow(lead,-1,p)%p for b in h))
    return lines


def special(q,p,w,indices,A,pairs):
    # Integer shifts X_i+j_i(q-j_i) have a common projective direction.
    J = indices
    r = [-j*(q-j)%p for j in J]
    d = len(A)-1
    g,h,h0 = [],[],[]
    for a,b in combinations(sorted(r),2):
        g = gcd(g, pairs[a,b,0], p)
    rows = [evaluated(A,v,0,p) for v in r]
    for row in rows:
        h = gcd(h,[row[d-a][a] for a in range(d+1)],p)
        h0 = gcd(h0,row[0],p)
    require(monomial(g) and monomial(h) and monomial(h0))
    finite, inf = set(),set()
    if len(g)>1 and len(h0)>1:
        require(q in (18,20) and all(j % 2 == (q//2 % 2) for j in J))
        c = [pow(-evaluated(A,v,1,p)[0][0],-1,p) for v in r]
        finite = plane([b*row[1][0]%p for b,row in zip(c,rows)],
                       [b*row[0][1]%p for b,row in zip(c,rows)],p)
    if len(h)>1:
        t = boundary(q,p,w,A)
        inf = plane([1,0,0,0],[t[j][1] for j in J],p)
    return finite,inf


def verify_four(q,p,ws,data,quad):
    require(len(set(quad)) == 4)
    by_x = {(-j*(q-j))%p:j for j in range(1,(q-3)//2+2)}
    J = sorted(by_x[r] for r in quad)
    # At these two tuples the origin is also possible.
    if (q,J) in [(18,[1,3,5,7]),(20,[2,4,6,8])]:
        planes = [special(q,p,w,J,A,pairs) for w,(A,pairs,_) in zip(ws,data)]
        common = set.intersection(*(f | h for f,h in planes))
        require(all(not(f & common) for f,h in planes))
        if not common:
            return
    i,j,k,l = J
    require(i>=2)
    g = igcd(i-1,j-1)
    # The first ratios separate the last two shifts. The second
    # ratios compare the lowest two powers on the exceptional axis.
    rs,bs = set(), set()
    for A,pairs,t in data:
        proj,lead = [],[]
        for a,b in combinations(quad,2):
            proj = gcd(proj,pairs[a,b,0],p)
        for v in quad:
            row = evaluated(A,v,0,p)
            lead = gcd(lead,[row[len(A)-1-a][a] for a in range(len(A))],p)
        if (len(proj)!=1 and not (q==20 and J==[2,4,6,8])) or not monomial(lead):
            continue
        if len(lead)==1:
            return
        if not all([t[k][1],t[l][1],t[i][0],t[j][0]]):
            continue
        rs.add(t[k][1]*pow(t[l][1],-1,p)%p)
        bs.add(pow(t[i][0],(j-1)//g,p)*pow(t[j][0],-(i-1)//g,p)%p)
    require(min(len(rs),len(bs))>=2)


def primary(q,p,ws):
    require(ws and p > 2*q)
    left = None
    data = []
    for w in ws:
        left,A,pairs = possibles(q,p,w,left)
        data.append((A,pairs,boundary(q,p,w,A)))
        print(q,p,w,len(left),'triples left',flush=True)
    count = 0
    for a,b,c in left:
        for r,s,e in left:
            if (r,s)!=(b,c) or (a,b,e) not in left or (a,c,e) not in left:
                continue
            verify_four(q,p,ws,data,(a,b,c,e))
            count += 1
    print(q,count,'quadruples checked, none survive',flush=True)


def symmetric(q,p,x):
    prime(p)
    require(p > 4*q and order(x,2*q,p))
    A=interpolate(q,x,x*x%p,p,samples(q,p))
    require(A[0][-1] and all(not row[-1] for row in A[1:]))
    return multisets(q,p,A,4,[])


# q, first prime, images of omega, second prime, image of x
CASES = [
    (11, 23, (2, 3, 4), 67, 3),
    (12, 37, (8, 23), 73, 7),
    (13, 53, (10, 13, 15), 53, 4),
    (14, 43, (2, 8, 27), 113, 2),
    (15, 61, (12, 15, 16, 22), 61, 4),
    (16, 97, (8, 12, 18, 27), 97, 19),
    (17, 103, (8, 9, 13, 14), 103, 3),
    (18, 109, (4, 34, 43), 73, 6),
    (19, 191, (5, 6, 25, 30, 36), 191, 11),
    (20, 101, (32, 39, 41, 44), 241, 5),
]


if __name__ == "__main__":
    for q, p, ws, r, x in CASES:
        primary(q, p, ws)
        require(not symmetric(q, r, x))
        print(q, "symmetric case passed", flush=True)
