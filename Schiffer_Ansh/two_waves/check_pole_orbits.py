"""Exact checks for pole-orbits-of-the-gap-map.md. Run with Python 3."""
from fractions import Fraction as Q
from itertools import product


def check_collar():
    h = Q(101, 100000)
    base = ((1+h)**4 - 1 + h*h)/(1-h)**4
    series = Q(1, 1000)/(Q(49, 100) - Q(1, 4))**2
    assert base + series < Q(22, 1000)
    print("collar bound", base + series, float(base + series))


# Signed real parameters with a = 1/2. The two reflections have
# squares of radii 1 and 1/4. All arithmetic below is rational.
def power_of_four(x):
    if x <= 0:
        return False
    while x < 1:
        x *= 4
    while x > 1:
        x /= 4
    return x == 1


def related(z, w):
    return power_of_four(z/w) or power_of_four(z*w)


def classify(p, orders):
    """Test (2), including automatic equality (4) for simple poles only."""
    threshold = 2*orders[p]
    worst = 0
    for z, j in orders.items():
        if related(z, p):
            for r2 in (Q(1), Q(1, 4)):
                worst = max(worst, j + orders.get(r2/z, 0))
    if worst < threshold:
        return "strict"
    if worst == threshold == 2 and all(
        j == 1 for z, j in orders.items() if related(z, p)
    ):
        return "simple equality"
    return "needs more information"


def check_orders():
    p = Q(3)
    for length in range(10):
        for word in product((Q(1), Q(1, 4)), repeat=length):
            z = p
            for r2 in word:
                z = r2/z
            assert related(z, p) and not related(-z, p)
    assert not related(p, Q(7))
    cases = [
        ({p: 2, -p: 50, Q(7): 80}, "strict"),
        ({p: 2, 1/p: 1}, "strict"),
        ({p: 1, 1/p: 1, 1/(4*p): 1}, "simple equality"),
        ({p: 2, 1/p: 2}, "needs more information"),
        ({p: 2, 1/(4*p): 3}, "needs more information"),
        # The large paired orders can occur several reflections away.
        ({p: 2, 16*p: 2, 1/(16*p): 3}, "needs more information"),
        ({p: 2, 16*p: 3}, "strict"),
    ]
    for orders, expected in cases:
        assert classify(p, orders) == expected
    print("reflection words", 2**10-1, "order tests", len(cases))


if __name__ == "__main__":
    check_collar()
    check_orders()
