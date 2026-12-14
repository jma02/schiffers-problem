"""Exact checks for shrinking-disks-at-singular-zeros.md. Requires SymPy."""

from collections import defaultdict
import sympy as sp


def step(poly, da, db, ell):
    # (D-A*z+B/z-ell) acting on P(z)*exp(a*z+b/z), factored
    # back to Laurent coefficients of P. da = a-A and db = b-B.
    out = defaultdict(int)
    for i, c in poly.items():
        out[i] += (i-ell)*c
        out[i+1] += da*c
        out[i-1] -= db*c
    return {i: c for i, c in out.items() if c}


def check_elimination(N, centers):
    terms = [{i: 2*i+3 for i in range(-N, N+1)} for _ in centers]
    q = N
    factors = 0
    for j, (A, B) in enumerate(centers):
        for ell in range(-q, q+1):
            terms = [step(p, a-A, b-B, ell)
                     for p, (a, b) in zip(terms, centers)]
            factors += 1
        assert not any(terms[:j+1])
        q += 2*q+1
        assert all(abs(i) <= q for p in terms for i in p)
    assert not any(terms)
    print("Eliminated", len(centers), "centers, degree", N, "factors", factors)


def check_vectors():
    t = sp.symbols("t")
    R = [(sp.Poly(1, t), sp.Poly(0, t)), (sp.Poly(0, t), sp.Poly(1, t))]
    for l in range(1, 32):
        R.append(tuple(2*l*t*x-y for x, y in zip(R[l], R[l-1])))
    count = 0
    for j in range(1, len(R)):
        a, b = R[j]
        assert b.degree() == j-1 and b.LC() == 2**(j-1)*sp.factorial(j-1)
        for l in range(j):
            x, y = R[l]
            det = x*b-y*a
            assert det.degree() == j-l-1
            if j == l+1:
                assert det == sp.Poly(1, t)
            count += 1
    print("Checked", count, "Bessel coefficient determinants.")


if __name__ == "__main__":
    check_elimination(2, [(3, 5), (-2, 4), (7, 1)])
    check_elimination(1, [(1, 1), (1, 1), (1, 2), (2, 1)])
    check_vectors()
