"""Exact real-parameter examples of adding disk images."""
from fractions import Fraction as F
from itertools import combinations


def check(data, disks):
    assert sum(abs(c)/(1-abs(p))**2 for p, c in data) < 1
    for (a, r), (b, s) in combinations(disks, 2):
        assert abs(a-b) > r+s
    for a, r in disks:
        assert abs(a) > 1+r
    for p, _ in data:
        assert all(abs(1/p-a) > r for a, r in disks)
        points = [1/p]+[a+r*r/(p-a) for a, r in disks]
        for z, (a, r) in zip(points[1:], disks):
            assert abs(z-a) < r
        assert all(abs(z) > 1 for z in points)
        images = [z+sum(c/(z-t) for t, c in data) for z in points]
        assert len(set(images)) == len(disks)+1


if __name__ == "__main__":
    p, c = F(1, 4), F(1, 16)
    assert c/(1-p)**2 == F(1, 9) and 1-c/p**2 == 0
    for n in (1, 2, 6, 20, 80):
        disks = [(i, F(1, 2)-F(1, 10**n)) for i in range(6, 6+n)]
        check([(p, c)], disks)
        check([(p, c), (-F(1, 2), F(1, 50)), (F(2, 3), -F(1, 100))], disks)
    print("Passed: one and three poles, added images, distinct neighbors, arbitrarily small sample gaps.")
