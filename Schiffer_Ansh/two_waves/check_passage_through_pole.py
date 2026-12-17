"""Exact checks for passing through one large intermediate coordinate."""
from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import product

# On a star with subdivided edges, cancel an arbitrary homogeneous suffix.
# A source on a reversed first edge changes sign and starts from the other end.
edges = [(0, 1), (0, 2), (0, 3), (1, 4), (2, 5), (3, 6)]
adj = {i: [] for i in range(7)}
for x, y in edges:
    adj[x].append(y)
    adj[y].append(x)
# Assign different invertible scalar L_xy to each orientation.
def L(x, y):
    return F(2 + 7*x + y)

def check(path):
    if not path[-1]:
        return
    for j, (x, y) in enumerate(zip(path, path[1:])):
        actual = 1 / L(y, x)
        reduced = [y]
        for i, r in zip(path[j+1:], path[j+2:]):
            actual *= -L(i, r) / L(r, i)
            if len(reduced) > 1 and reduced[-2] == r:
                reduced.pop()
            else:
                reduced.append(r)
        if reduced[1:2] == [x]:
            expected = -1 / L(x, y)
            reduced = reduced[1:]
            start = y
        else:
            expected = 1 / L(y, x)
            start = x
        assert len(set([start] + reduced)) == len(reduced) + 1
        for i, r in zip(reduced, reduced[1:]):
            expected *= -L(i, r) / L(r, i)
        assert expected == actual

def walks(path):
    check(path)
    if len(path) < 9:
        for nxt in adj[path[-1]]:
            walks(path + [nxt])

for root in range(1, 7):
    walks([root])
for n, m in product(range(-35, 36, 2), range(19)):
    v = F(n, 2)
    direct = sum((-1)**j * comb(m,j)*v/(v+j) for j in range(m+1))
    coefficient = F(1, factorial(m)*prod(v+j for j in range(1,m+1)))
    assert direct == factorial(m)**2 * coefficient
    assert abs(coefficient) <= F(2**m, factorial(m))
    if n == 1:
        assert coefficient == F(4**m, factorial(2*m+1))
# Bound the complete tail by a geometric sum at |pc| <= 1/3.
assert F(2,3) + F(2,9)/(1-F(2,9)) < 1
print("Walk cancellation, mixed signs of half powers, sine and tail bound passed.")
