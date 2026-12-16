"""Exact checks for one-exceptional-reflected-pair.md. Run with Python 3."""
from fractions import Fraction as F
from itertools import product


def check_relations():
    # Enumerate every subspace of F_2^2 x F_2^2 by adjoining vectors.
    zero = frozenset([0])
    spaces = {zero}
    todo = [zero]
    while todo:
        sub = todo.pop()
        for new in range(1, 16):
            if new in sub:
                continue
            enlarged = sub | frozenset(new ^ a for a in sub)
            if enlarged not in spaces:
                todo.append(enlarged)
                spaces.add(enlarged)
    assert len(spaces) == 67
    tested = 0
    for sub in spaces:
        pairs = {(x >> 2, x & 3) for x in sub}
        if len({x for x, y in pairs}) != 4 or len({y for x, y in pairs}) != 4:
            continue
        tested += 1
        left = {x for x, y in pairs if not y}
        right = {y for x, y in pairs if not x}
        assert {y for x, y in pairs if x in left} == right
        assert {x for x, y in pairs if y in right} == left
        if left == {0} or right == {0}:
            assert left == right == {0} and len(pairs) == 4
    print(tested, "linear relations with both projections onto")


def check_orders():
    count = 0
    for d, e in product(range(1, 121), repeat=2):
        if e < d:
            continue
        left = d - F(1, 4)
        right = F(d + e, 2) - F(1, 4)
        assert F(2 * d - 1, 2) < left < d
        assert F(d + e - 1, 2) < right < F(d + e, 2)
        assert F(d, 2) < left and F(e, 2) < right
        gamma = right / e
        assert gamma < 1
        if e > d:
            b = max(1, gamma / (1 - gamma))
            assert b < F(d + e, e - d)
        count += 1
    print(count, "pairs of orders through 120")


def check_example():
    p = F(10)
    q = 1 / p
    assert p != 2 ** 3 and 2 ** 3 < p < 2 ** 4
    r1, r2 = F(49, 100), F(101, 100)
    assert p**2 / (p + r2)**2 > F(4, 5)

    def cost(m):
        return F(1, 10 ** (m + 2)) * (
            2 / (p - r2)**3 + m / (r1 - q)**(m + 1))

    assert cost(2) < F(1, 100)
    # Each summand decreases, since (m+1)/m <= 3/2 for m>=2.
    assert F(3, 2) / (10 * (r1 - q)) < 1
    assert all(cost(m + 1) < cost(m) for m in range(2, 101))
    eps = F(1, 10**4)
    # 1/(1/t - 1/p)^2 = p^2 t^2 / (t-p)^2.
    h = (eps, -p**2)
    v = (eps * p**4, 2 * eps * p**3)
    assert h[0] * v[1] != v[0] * h[1]
    print("collar bound at m=2", float(cost(2)), "principal parts", h, v)


if __name__ == "__main__":
    check_relations()
    check_orders()
    check_example()
