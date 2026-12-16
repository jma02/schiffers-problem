"""Exact computations for prime-angle-crossings.md. Python >=3.8.

Run in the same directory as check_circular_crossing.py.
For the prime calculation the list entries of mixed coefficients
are consecutive blocks of six n-coefficients for ascending s powers.
"""
from check_circular_crossing import (defect, prime, require, order,
                                     multisets, samples)
from math import prod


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



def fast(p, x, q, m, w=None, order_n=0):
    """Two sectors carrying the shifted exponent n. If w is None, compute
    the first defect divided by omega-1 over F_q through n^5. Otherwise
    use the actual omega and the fixed positive multiple order_n of q.
    """
    jet = w is None
    if jet:
        require(p==q==m and order_n==0)
    width = 6 if jet else 1
    prev = {}
    phase = [j%p if jet else (pow(w,j,p)-1)%p for j in range(m+1)]
    invs = {a:pow(a,-1,p) for a in range(1,p)}
    # Multiply by (1-x*w)^2 (1-v)^2 before extracting coefficients.
    weights=[(r,l,-b*c) for r,b in enumerate((1,-2*x,x*x))
                        for l,c in enumerate((1,-2,1)) if r+l>0]
    for h in [0,1]:
        prev[h,0,0]=([], [2*h-1]+[0]*(width-1))
    for d in range(1,m+1):
        length=(1+d//2)*width
        tot=[0]*length
        diff=[0]*length
        for a in range(1,d):
            b=d-a
            for h in [0,1]:
                v=[0]*length
                for r,l,u in weights:
                    if a>r and b>l:
                        for i,c in enumerate(prev[h,a-r,b-l][0]):
                            v[i]+=u*c
                f=prev.get((h,a-1,b-1))
                if f:
                    for i,c in enumerate(f[1],width):
                        v[i]+=x*c
                v=[i%p for i in v]
                fixed, shifted=(b,a) if h else (a,b)
                inv = invs[(order_n+shifted)%p]
                coeff = inv*invs[fixed%p]%p
                row = []
                for i,c in enumerate(v):
                    z = (c*coeff - (inv*row[-1] if i%width else 0))%p
                    row.append(z)
                    tot[i]+=z
                    diff[i]+=z*phase[b]
                prev[h,a,b]=v,row
        if d==m:
            return [v%p for v in diff[width:]]
        if d%q:
            adj = [v*invs[phase[d]]%p for v in diff]
        else:
            adj = [v*invs[2]%p for v in tot]
        prev[1,d,0]=[],[(v-u)%p for v,u in zip(adj,tot)]
        prev[0,0,d]=[],[(-v)%p for v in adj]
    raise ArithmeticError


def forms_mod_prime(p):
    d=(p-3)//2
    xs=[v for v in range(1,p-1) if v<=pow(v,-1,p)]
    zs=[(x+pow(x,-1,p))%p for x in xs]
    require(len(xs)==d+1 and len(set(zs))==d+1)
    P=[]
    for x in xs:
        raw=fast(p,x,p,p)
        require(all(v==0 for v in raw[::2]))
        inv=pow(x**(d+1)*(x+1),-1,p)
        # Exact one-integration formula at s=0 after omega -> 1.
        for b in range(3):
            c=sum(2*pow(j,-2*b,p)*pow(x,j,p) for j in range(1,p))
            require((raw[2*b+1] - c) % p == 0)
        P.append({(a,b):inv*raw[6*a+2*b+1]%p
                  for a in range(d+1) for b in range(3)})
    G=lagrange(zs,p)
    # all coefficients including checks
    forms=[]
    for h in range(3):
        F={}
        for a in range(d+1):
            for b in range(d+1):
                c=sum(tab.get((a,h),0)*r[b] for tab,r in zip(P,G))%p
                if c:
                    require(a+b<=d)
                    F[a,b]=c
        forms.append(F)
    return forms


def missing_rank(p,forms,d,e):
    # Column (a,b) represents s^a Z^b T^(e-a-b).
    ix={(a,b):z for z,(a,b) in enumerate((a,b) for a in range(e+1) for b in range(e+1-a))}
    pivots={}
    for F in forms:
        for i in range(e+1-d):
            for j in range(e+1-d-i):
                row=[0]*len(ix)
                for (a,b),c in F.items():
                    row[ix[a+i,b+j]]=c
                for k in range(len(row)):
                    if not row[k]%p:
                        continue
                    if k not in pivots:
                        inv=pow(row[k],-1,p)
                        pivots[k]=[(l,r*inv%p) for l,r in enumerate(row) if r%p]
                        break
                    v=row[k]%p
                    for l,r in pivots[k]:
                        row[l]-=v*r
    return len(ix)-len(pivots)


def symmetric_table(q, x, w, p, N):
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
        row = fast(p, x, q, m, w, n)
        require(row[-1]==0)
        if q<=13 and n==N[0]:
            require(row[:-1]==defect(q,m,n,x,w,p))
        row = row[:-1]
        scale = prod(u+j*(m-j) for j in range(1, q))*pow(n, -1, p)
        for i, b in enumerate(basis):
            for a, c in enumerate(row):
                A[i][a] = (A[i][a] + b*c*scale) % p
    return A



def symmetric_count(q, p, x):
    prime(p)
    require(order(x,2*q,p) and p>4*q)
    A=symmetric_table(q,x,x*x%p,p,samples(q,p))
    require(A[0][-1] and all(not row[-1] for row in A[1:]))
    return multisets(q,p,A,3,[])


# Angle denominator, auxiliary prime and images of x.
CASES = [
    (7, 29, [4]),
    (11, 67, [3, 5]),
    (13, 53, [4]),
    (17, 103, [3, 10]),
    (19, 191, [11]),
    (23, 139, [8, 10]),
    (29, 233, [29, 49]),
    (31, 311, [11, 41]),
    (37, 149, [4, 7]),
    (41, 739, [8, 47]),
    (43, 173, [4, 9]),
]


def verify(q, p, roots):
    prime(q)
    d = (q-3)//2
    e = 3*d-2
    require(missing_rank(q,forms_mod_prime(q),d,e)==0)
    print(q, (e+1)*(e+2)//2, "pivots",flush=True)
    left = None
    for x in roots:
        ans = symmetric_count(q,p,x)
        left = ans if left is None else left & ans
        print(q,p,x,len(ans),"triples,",len(left),"survive",flush=True)
    require(left==set())


if __name__ == "__main__":
    for case in CASES:
        verify(*case)
