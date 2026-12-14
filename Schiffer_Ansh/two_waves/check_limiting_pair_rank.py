"""Exact algebra checks for four-real-equations-at-a-limiting-pair.md.

Integer pairs represent real and imaginary parts. These checks concern
only the differential and matrix identities, not the continuation proof.
"""
from fractions import Fraction as F
from itertools import product


def differential():
    # J(0,t)=1. Before taking real parts the chain rule gives
    # P_x dz + P_y conjugate(dz) + mu dw.
    values = list(product(range(-1, 2), repeat=2))
    count = 0
    for (a,b), (c,d), (e,f), (s,t), (x,y) in product(values, repeat=5):
        raw = a*s-b*t + c*s+d*t + e*x-f*y
        row = (a+c, d-b, e, -f)
        assert raw == sum(r*v for r,v in zip(row, (s,t,x,y)))
        count += 1
    print(count, "real differential checks passed")


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in rows[1:]])
               for j,x in enumerate(rows[0]))


def drop(matrix, i, j):
    return [r[:j]+r[j+1:] for r in matrix[:i]+matrix[i+1:]]


def tangent_checks():
    # Three independent rows killing v, and a fourth linear combination.
    # Each coordinate is permitted to be the normalized one.
    count = 0
    for v in product((-2,-1,1,2), repeat=4):
        rows = [[v[3]*int(i == j) for j in range(3)]+[-v[i]]
                for i in range(3)]
        rows.append([sum(r[j] for r in rows) for j in range(4)])
        assert det(rows) == 0
        for i in range(4):
            cof = [(-1)**(i+j)*det(drop(rows,i,j)) for j in range(4)]
            for h in range(4):
                assert cof[h] != 0
                tangent = [F(c, cof[h]) for c in cof]
                assert tangent == [F(x,v[h]) for x in v]
                assert all(sum(x*y for x,y in zip(r,tangent)) == 0 for r in rows)
                count += 1
    print(count, "choices of normalized tangent passed")

    # At rank two even fixing the first coordinate can allow different
    # tangent lines, with both complex projections regular.
    matrix = [[1,0,-1,0], [0,1,0,-1], [2,3,-2,-3], [3,2,-3,-2]]
    assert det([row[:2] for row in matrix[:2]]) == 1
    assert all(det(drop(matrix,i,j)) == 0 for i,j in product(range(4), repeat=2))
    for slope in (-1, 0, 1):
        v = (1, slope, 1, slope)
        assert all(sum(x*y for x,y in zip(r,v)) == 0 for r in matrix)
    print("Rank-two ambiguity verified")


if __name__ == "__main__":
    differential()
    tangent_checks()
