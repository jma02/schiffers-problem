"""Exact finite tests for derivatives-of-the-four-real-total-fields.md.

Requires SymPy. The polynomial pairs in this script are algebraic models,
not claims of realizability as scattering patterns.
"""
from math import comb
from sympy import Matrix, symbols, eye, zeros, Function, diff, exp, expand


def ranks():
    # Work in two variables. At a=(1,0), b=(0,1), the constraints
    # on P,Q are respectively the first and last coefficients.
    # Row equation P*Q0-Q*P0=0 checked independently by elimination.
    ntests = 0
    for r in (1, 2, 3, 4):
        for p0, q0 in (([0]*r+[1], [1]+[0]*r),
                       ([0]*r+[1], [1]+[0]*(r-1)+[1]),
                       ([1]+[0]*r, [0]*r+[1])):
            j = int(p0[0] != 0)+int(q0[-1] != 0)
            for m in range(9):
                mat = zeros(m+r+3, 2*(m+1))
                for i in range(m+1):
                    for t in range(r+1):
                        mat[i+t, i] = q0[t]
                        mat[i+t, i+m+1] = -p0[t]
                mat[-2, 0] = mat[-1, -1] = 1
                rank = 2*mat.rank()
                assert rank == 4*(m+1)-2*max(0, m-r+1-j)
                if m and r+j >= 2:
                    assert rank >= 2*m+6
                ntests += 1
    for n in range(2, 8):
        for m in range(1, 11):
            assert sum(comb(i+n-2, n-2) for i in range(m+1)) == comb(m+n-1, n-1)
    print(ntests, "homogeneous polynomial rank tests and 60 hyperplane counts")


def reflections():
    for n in range(2, 9):
        a = eye(n)[:, 0]
        for b in (-a, eye(n)[:, 1], (3*a+4*eye(n)[:, 1])/5):
            v = a-b
            normal = v*v.T/v.dot(v)
            ref = eye(n)-2*normal
            proj = eye(n)-normal
            assert ref*a == b and ref*ref == eye(n)
            assert proj*ref == proj
            assert proj*a == proj*b
            # Powers of different total degrees still have the same
            # two multipliers for this pair of reflected observations.
            theta = Matrix(range(1, n+1))/n
            def multipliers(y):
                t = proj*y
                return Matrix([1+t[0]+4*t[1]**3, t[1]**2+t[0]**5])
            assert multipliers(theta) == multipliers(ref*theta)
    print("reflection identities for 21 pairs in dimensions two to eight")


def phases():
    # Distinct frequencies along a generic rational unit direction.
    vectors = [Matrix(q) for q in ((0, 0), (2, 0), (-1, 1), (3, 4))]
    for t in range(12, 24):
        d = Matrix([1-t*t, 2*t])/(1+t*t)
        assert d.dot(d) == 1
        freqs = {v.dot(d)+s for v in vectors for s in (-1, 1)}
        assert len(freqs) == 2*len(vectors)
    print("outgoing and incoming phases separated in 12 examples")


def stream():
    x, y, l, m, k = symbols("x y l m k")
    psi = Function("p")(x, y)
    def grad(f):
        return Matrix([diff(f, x), diff(f, y)])
    def div(f):
        return diff(f[0], x)+diff(f[1], y)
    def helm(f):
        return div(grad(f))+k**2*f
    j = Matrix([[0, -1], [1, 0]])
    L = Matrix([l, m])
    e = exp(l*x+m*y)
    z = e*j*grad(psi)
    assert expand(div(z)-L.dot(z)) == 0
    shifted = helm(psi)+2*L.dot(grad(psi))+L.dot(L)*psi
    delta = z.applyfunc(helm)-e*j*grad(shifted)
    assert delta.applyfunc(expand) == zeros(2, 1)
    print("divergence, rotation, exponential factor and shifted equation checked")


if __name__ == "__main__":
    ranks()
    reflections()
    phases()
    stream()
