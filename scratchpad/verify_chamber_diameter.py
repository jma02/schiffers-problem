"""Verify the two rational lower bounds in the planar chamber diameter proof."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import isqrt
import numpy as np


def interior_edge_neighbors(m, cuts):
    # Twice the six vertex-direction projections, in units of h.
    def projections(point):
        i, j = point
        return (2*i+j, i+2*j, j-i, -2*i-j, -i-2*j, i-j)

    def in_half_hexagon(point):
        i, j = point
        return j >= 0 and max(abs(i), abs(j), abs(i+j)) <= m

    triangles = []
    bound = isqrt(3*m*m)
    for i in range(-m, m):
        for j in range(m):
            a, b, c, d = (i,j), (i+1,j), (i,j+1), (i+1,j+1)
            for triangle in ((a,b,c), (b,c,d)):
                if all(map(in_half_hexagon, triangle)) and all(
                    min(projections(p)[direction] for p in triangle) <= bound
                    for direction in cuts
                ):
                    triangles.append(triangle)

    owners = defaultdict(list)
    for index, triangle in enumerate(triangles):
        for edge in combinations(sorted(triangle), 2):
            owners[edge].append(index)

    triangle_edges = [[] for _ in triangles]
    neighbors = []
    for incident in owners.values():
        if len(incident) == 2:
            for index in incident:
                triangle_edges[index].append(len(neighbors))
            neighbors.append([])
    for edges in triangle_edges:
        for i, j in combinations(edges, 2):
            neighbors[i].append(j)
            neighbors[j].append(i)
    return neighbors


def certify(m, cuts, tau1000):
    neighbors = interior_edge_neighbors(m, cuts)
    n = len(neighbors)
    if n != 54218:
        raise ValueError(f"Unexpected number of interior edges: {n}")
    # Sentinel n has value zero. Dot products below only generate a witness.
    adj = np.array([row + [n]*(4-len(row)) for row in neighbors])
    alpha = 12*m*m

    def apply(x):
        padded = np.append(x, 0.0)
        return (4*alpha - tau1000/1000)*x - alpha*padded[adj].sum(axis=1)

    v = np.zeros(n)
    r = np.ones(n)
    p = r.copy()
    rr = np.sum(r*r)
    for _ in range(3000):
        ap = apply(p)
        step = rr/np.sum(p*ap)
        v += step*p
        r -= step*ap
        new_rr = np.sum(r*r)
        if new_rr < 1e-16:
            break
        p = r + (new_rr/rr)*p
        rr = new_rr
    w = list(map(int, np.rint(1e10*v/np.max(np.abs(v)))))

    # Every entry and operation from here on is an exact integer or rational.
    least = min((4000*alpha-tau1000)*w[i] -
                1000*alpha*sum(w[j] for j in row)
                for i, row in enumerate(neighbors))
    if min(w) <= 0 or least <= 0:
        raise ArithmeticError("The proposed integer vector failed the positivity test")
    tau = Fraction(tau1000, 1000)
    corrected = tau/(1 + Fraction(1893, 10000)**2*tau/(3*m*m))
    if corrected <= Fraction(747, 100)**2:
        raise ArithmeticError("The corrected eigenvalue bound is too small")
    print(cuts, n, min(w), least)


if __name__ == "__main__":
    for cuts in ((5, 0, 1), (0, 2, 4)):
        certify(112, cuts, 55808)
