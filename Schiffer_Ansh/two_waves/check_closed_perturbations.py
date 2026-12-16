"""Finite algebra and bookkeeping for the closed deformation space.
The infinite-dimensional and scattering arguments are in the proof.
"""

from fractions import Fraction as F


for b in range(2, 18):
    for n in range(2, 7):
        for p in (0, 1, 4, 75):
            for m in range(1, 13):
                s = p + m
                d = (b+1)*s+1
                assert (b+1)*(d-s) > b*d
                for q in (1, 2, 10, 100):
                    J = p + m + q*(n+1)+1
                    assert 2*J > p + m + J + q*(n+1)
print("Finite-difference covering and variable segment counts checked.")

for a in range(1, 61):
    paid = sum(F(1, 2**(m-a+1)) for m in range(a+1, 101))
    tail = F(1, 2**(101-a))
    assert paid+tail == F(1, 2)
for norm in (0, 1, 10, 500):
    assert F(norm, 4*(1+norm)) < F(1, 2)
print("Budgets checked, including the full geometric tail.")

from sympy import Matrix, eye

for n in (2, 5, 9):
    # Abstract coordinate model with a nonzero small summable perturbation.
    T = eye(n+3)[:n, :]
    B0 = T.T
    E = Matrix(n+3, n, lambda i, j: F((-1)**(i+j), 2**(5+i+j)))
    B = B0+E
    assert T*B0 == eye(n)
    assert max(sum(abs(x) for x in row) for row in (T*E).tolist()) < F(1, 2)
    left = (T*B).inv()*T
    assert left*B == eye(n)
    P = B*left
    assert P*P == P and P*B == B
    mass = Matrix([[i+1 for i in range(n+3)]])
    r = 0
    row = mass*B
    correction = eye(n)-eye(n)[:, r]*row/row[r]
    corrected = B*correction
    assert mass*corrected == Matrix.zeros(1, n)
    assert corrected[:, 1:].rank() == n-1
    projection = corrected*left
    assert projection**2 == projection
    assert projection*corrected == corrected
print("Left inverse, projection and mean correction checked.")
