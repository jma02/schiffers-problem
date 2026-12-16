"""Exact algebra for two-patterns-on-the-observation-sphere.md.

Requires SymPy. No obstacle or PDE solver is used.
"""
from sympy import Matrix, I, eye, zeros, Rational as Q, kronecker_product

X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, I], [-I, 0]])
Z = Matrix([[1, 0], [0, -1]])
def generators(n):
    if n < 4:
        return [X, Y, Z][:n]
    prev = generators(n-2)
    return ([kronecker_product(Z, x) for x in prev] +
            [kronecker_product(g, eye(prev[0].rows)) for g in [X, Y]])

for n in range(2, 9):
    g = generators(n)
    d = g[0].rows
    E = eye(d)
    O = zeros(d)
    for i in range(n):
        assert g[i].H == g[i]
        for j in range(n):
            assert g[i]*g[j]+g[j]*g[i] == (2 if i == j else 0)*E
    def gamma(t):
        return sum((a*b for a,b in zip(t,g)), O)
    x = Matrix([(-1)**j * (j+1) for j in range(n)])
    h = 2*sum(range(1,n)) + 1
    p = Matrix(list(range(1,n)) + [h])
    # Reflect the last coordinate vector for a rational unit normal.
    e0 = eye(n)[:, -1]
    nu = e0 - 2*p.dot(e0)*p/p.dot(p)
    assert nu.dot(nu) == 1
    N, R, e = gamma(nu), gamma(x), g[0]
    assert (N**2).expand() == E
    assert (N*e*R*N*N-N*e*R).expand() == O
    assert sum((a*e*a for a in g), O) == (2-n)*e
    for j in range(n):
        assert (g[j]*e*R-e*R*g[j]+2*x[j]*e-(2*R if j == 0 else O)).expand()==O
    cross = sum(((x[i]*nu[j]-x[j]*nu[i])*g[i]*g[j]
                 for i in range(n) for j in range(i+1,n)), O)
    assert (e*R*N-x.dot(nu)*e-e*cross).expand()==O
    for t in (Q(1, 1), Q(1, 2), Q(1, 3), Q(1, 30)):
        c = (1-t*t)/(1+t*t)
        s = 2*t/(1+t*t)
        A, B = E+c*e+s*g[1], E+c*e-s*g[1]
        assert (A.H*B-c*A.H*e*B).expand()==O
        if c > 0:
            assert -2*(n-2)+2*(n-1)/c > 2
    print("Dimension", n, "matrix size", d, "passed")

for a,b in ((0,0),(1,2),(-2,4),(5,0)):
    z = a+I*b
    theta = Matrix([2*a,2*b,1-a*a-b*b])/(1+a*a+b*b)
    C = eye(2)+theta[0]*X+theta[1]*Y+theta[2]*Z
    assert C.rank()==1 and C[0,1]==z*C[0,0]
print("Stereographic relation passed")
