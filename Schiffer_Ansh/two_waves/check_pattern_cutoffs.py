"""Tests for lower-bounds-beyond-exponent-four.md. Requires python-flint."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys


def compare(u, t):
    sigma = min(2, u/2)
    assert 1 <= t < sigma
    rho, mu = (2*t+sigma)/3, (t+2*sigma)/3
    delta = (mu/2+1)/2
    cutoff = (2*mu+min(5, u))/2
    assert t < rho < mu < sigma
    assert mu < 2*delta < 2 <= 2*t
    assert 2*mu < cutoff < min(5, u)
    assert 2*u-2*cutoff > 0
    if u > 4:
        cut4 = (4+min(u, Q(19, 4)))/2
        assert 4 < cut4 < min(5, u)
        assert min(cut4, Q(9, 2))/2 > 2
        assert 2*u-2*cut4 > 0


def bounds(cost):
    assert 4 <= cost <= 8
    if cost <= 6:
        lower = upper = cost-2
        assert 2+2*(upper/2) == cost
    else:
        lower, upper = 2*cost/3, 2*cost-8
        assert 4+upper/2 == cost
    assert lower <= upper <= 8
    return lower, upper


if __name__ == "__main__":
    for n in range(201, 601):
        u = Q(n, 100)
        for i in (0, 1, 50, 99, 100):
            compare(u, 1+(min(2, u/2)-1)*Q(i, 101))
    for n in range(400, 801):
        lo, hi = bounds(Q(n, 100))
        if n % 100 == 0:
            print("cost", n//100, "attainable", lo, "upper", hi)
    for h in (Q(1, 10**j) for j in range(1, 51)):
        compare(2+h, 1+h/3)
        compare(4-h, 2-h)
        compare(4+h, 2-h)
    directory = Path(__file__).resolve().parent
    sys.path.insert(0, str(directory))
    run_path(str(directory/"check_endpoint.py"), run_name="__main__")
