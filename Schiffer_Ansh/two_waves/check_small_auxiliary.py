"""Finite checks of the orbit and size tests for one-possible-small-auxiliary-set.md."""
from math import pi, sqrt
from itertools import combinations


def rotations():
    for order in range(2, 15):
        grid = 6*order
        step = grid//order
        possible = set()
        for a,b in combinations(range(grid), 2):
            pair = {a,b}
            copies = [{(d+j*step) % grid for d in pair} for j in range(order)]
            if len(set.union(*copies)) <= 3 and all(pair & q for q in copies):
                possible.add(min(b-a, grid-b+a))
        assert possible == ({grid//order} if order <= 3 else set())
    print("rotation orders 2 through 14 checked")


def parity():
    for permutation, counts in [([1,0], (2,2)), ([0,2,1], (4,2))]:
        size = len(permutation)
        assert all(permutation[permutation[i]] == i for i in range(size))
        fixed = sum(permutation[i] == i for i in range(size))
        # Twice the dimensions on a single copy, using trace = fixed.
        assert (size+fixed, size-fixed) == counts
    print("both reflection parity counts checked")


def areas():
    j = 2.404825557695773
    for k in (.1, .7, 1., 7., 20.):
        v = pi*(j/k)**2
        diameter_area = 2*sqrt(pi)*sqrt(2*v)
        limit = sqrt(2)*pi*j/k
        assert abs(2*limit-diameter_area) < 1.e-12
        assert abs((2*limit)**2/(4*pi)-2*v) < 1.e-10
    print("planar upper bound on k times perimeter =", sqrt(2)*pi*j)


if __name__ == "__main__":
    rotations()
    parity()
    areas()
