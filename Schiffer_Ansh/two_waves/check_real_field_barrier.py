"""Finite checks of direction, ray and dimension statements."""
from itertools import combinations, product


def square(x, y):
    return x*x + y*y


def ray_check():
    tests = 0
    for a, b in ((1, 0), (0, 1), (3, 4), (5, -12), (-8, 15)):
        for x, y in product(range(-4, 5), repeat=2):
            side = 1 if a*y - b*x >= 0 else -1
            for t in (1, 2, 20):
                xx, yy = x - side*b*t, y + side*a*t
                for j in range(-5, 6):
                    before = square(x-j*a, y-j*b)
                    after = square(xx-j*a, yy-j*b)
                    assert after - before >= t*t*square(a, b)
                    tests += 1
    return tests


def direction_check():
    # A nonzero line of centers can obey (4) only at a single signed pair.
    directions = [(1, 0), (0, 1), (3, 4), (3, -4), (5, 12)]
    signed = directions + [(-x, -y) for x, y in directions]
    for a, b in signed:
        admissible = {(x, y) for x, y in signed if b*x == a*y}
        assert admissible == {(a, b), (-a, -b)}
    # Re(p) has one cosine and one sine coefficient per unoriented axis.
    for u, v in combinations(signed, 2):
        opposite = u == (-v[0], -v[1])
        axes = {min(w, (-w[0], -w[1])) for w in (u, v)}
        kernel = 4-2*len(axes)
        assert kernel == (2 if opposite else 0)
        for h in (4, 5, 6, 7):
            assert (8-h <= kernel) == (opposite and h >= 6)


def orbit_check():
    for order in range(2, 20):
        for offset in range(1, 2*order):
            orbit = {(j+2*m) % (2*order) for j in (0, offset)
                     for m in range(order)}
            if len(orbit) <= 3:
                assert (order == 2 and offset == 2) or (
                    order == 3 and offset in (2, 4))


if __name__ == "__main__":
    print(ray_check(), "integer squared-distance comparisons")
    direction_check()
    orbit_check()
    print("Direction, kernel and orbit checks passed.")
