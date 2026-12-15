"""Elementary checks for the visible-boundary proof.
The filling example concerns geometry alone, without scattering.
"""
from itertools import combinations, product


def ratios():
    points = [(1, x+1j*y) for x, y in product(range(-2, 3), repeat=2)]
    points += [(0, 1)]
    pairs = 0
    for (a, b), (c, d) in combinations(points, 2):
        # Values of (U1,U2) on a nonjoint zero of the first combination.
        x, y = b, -a
        assert a*x+b*y == 0 and c*x+d*y != 0
        pairs += 1
    print(pairs, "distinct pairs of amplitude and phase ratios")


def cube():
    count = 0
    for u in product((-1, 0, 1), repeat=8):
        mass = sum(x*x for x in u)
        if not mass:
            continue
        halves = u[:4], u[4:]
        if all(sum(x != 0 for x in h) <= 2 for h in halves):
            projection4 = sum(sum(h)**2 for h in halves)
            assert 4*mass-projection4 >= 2*mass
            count += 1
    print(count, "half-cube projection inequalities")


def filling():
    grid = set(product(range(25), repeat=2))
    D = set(product(range(4, 15), range(5, 20)))
    K = set(product(range(11, 20), range(7, 17)))
    hidden = set(product(range(7, 9), range(8, 11)))

    def outside(solid):
        seen = {(0, 0)}
        stack = list(seen)
        while stack:
            x, y = stack.pop()
            for p in ((x+1, y), (x-1, y), (x, y+1), (x, y-1)):
                if p in grid and p not in solid and p not in seen:
                    seen.add(p)
                    stack.append(p)
        return seen

    assert outside(K) != outside(K | hidden)
    assert outside(D | K) == outside(D | K | hidden)
    assert outside(D | hidden) == outside(D)
    assert outside(D | K) != outside(D)
    print("Distinct solids with identical accessible regions checked")


if __name__ == "__main__":
    ratios()
    cube()
    filling()
