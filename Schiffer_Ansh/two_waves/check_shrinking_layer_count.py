"""Finite checks of subdivision, doubling counts and logarithmic weights."""
from functools import lru_cache
from itertools import product
from math import exp, fsum, log, pi, cos


@lru_cache(None)
def trees(depth):
    # A tuple of consecutive left-to-right leaf depths, starting at zero.
    if depth == 0:
        return [(0,)]
    lower = trees(depth-1)
    return [(0,)] + [tuple(k+1 for k in a+b) for a, b in product(lower, repeat=2)]


def check_trees():
    count = 0
    for leaves in trees(4):
        # The radius after a horizontal step is one leaf length.
        depth = 0
        x = 0
        cost = 0
        for k in leaves:
            assert x % (1 << (4-k)) == 0
            cost += 1+max(0, depth-k)
            depth = k
            x += 1 << (4-k)
        cost += depth
        assert x == 16 and cost <= 3*len(leaves)
        count += 1
    print("Dyadic trees checked:", count)


def check_weights():
    # In units of epsilon^2 take t0=A and t=A/2^j.
    for A in (1, 2, 7, 10**4):
        for b in range(-70, 401):
            r = exp(-b/4)
            w = 1/log(exp(2)+1/r)
            total = 0.
            for j in range(200):
                t = A/2**j
                if r >= t/100:
                    break
                L = log(t/r)
                assert log(exp(2)+1/r) <= L + 3 + j*log(2)
                assert 1/L <= (4+j)*w
                total += (j+1)*t/L
            assert total <= 24*A*w
    print("Geometric weight checks passed")


def check_equal_sizes():
    # Jensen's inequality with deliberately unequal covers.
    for d in range(1, 14):
        eps = 2.**(-d)
        for lam in (0.01, 1.e-12, 1.e-40):
            masses = [2.**(-j) for j in range(1, 61)]
            radii = [lam*x/fsum(masses) for x in masses]
            number = len(radii)
            weights = fsum(1/log(exp(2)+eps**2/r) for r in radii)
            assert weights <= number/log(exp(2)+eps**2*number/lam)
    # The six local comparison disks cover the full double disk.
    assert max(1.5**2, 4+1.5**2-6*cos(pi/6)) < 1.6**2
    print("Unequal radii and local covering checks passed")


if __name__ == "__main__":
    check_trees()
    check_weights()
    check_equal_sizes()
