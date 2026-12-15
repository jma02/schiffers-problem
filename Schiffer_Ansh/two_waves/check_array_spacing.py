"""Deterministic checks for spacing-for-unbounded-disk-counts.md."""
from fractions import Fraction as F
from math import sqrt


def powers():
    def margin(t):
        return (2-t) - 2*t/(2-t)
    endpoint = 3-sqrt(5)
    assert abs(margin(endpoint)) < 1e-14
    for i in range(101):
        t = F(i,100)
        assert (margin(t) > 0) == (float(t) < endpoint)
    # a=epsilon, b=a^p. At threshold both comparisons have equal powers.
    p = 2/(2-endpoint)
    assert abs(p*endpoint-(2-endpoint)) < 1e-14
    assert abs(p*(2-endpoint)-2) < 1e-14
    for alpha in (.5, .75, endpoint, .8):
        print(alpha, "lower minus upper exponent", -margin(alpha))


def configurations():
    # n small disks in a bounded interval, with gap at least sqrt(radius).
    for n in (2, 16, 256, 4096):
        r = F(1,16*n*n)
        gap = F(1,n)-2*r
        assert gap > 0 and gap**2 >= r
    # The two inequalities alone do allow a post-threshold power choice.
    # Take alpha=4/5, b=a^(8/5), c=1, L=10.
    for j in (2, 3, 4, 5):
        t = F(1,j)
        a, b = t**25, t**40
        assert 0 < b < a
        assert t**48 >= a*a/30
        assert t**32 <= 2*t**30
    print("unbounded count example and post-threshold powers checked")


if __name__ == "__main__":
    powers()
    configurations()
