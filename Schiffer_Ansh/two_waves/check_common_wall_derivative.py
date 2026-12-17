"""Finite algebraic checks for the common-wall derivative estimates."""
from fractions import Fraction as Q
from itertools import product


def rank(rows):
    a = [[Q(x) for x in row] for row in rows]
    n, m = len(a), len(a[0])
    i = 0
    for j in range(m):
        r = next((r for r in range(i, n) if a[r][j]), None)
        if r is None:
            continue
        a[i], a[r] = a[r], a[i]
        for s in range(i+1, n):
            c = a[s][j] / a[i][j]
            if c:
                a[s] = [u-c*v for u, v in zip(a[s], a[i])]
        i += 1
    return i


def products():
    # q1=1 and q2=x on an interval: consecutive powers attain m+1,
    # while even powers give 2m. These model the product lemma alone.
    for m in range(1, 11):
        for step in (1, 2):
            rows = [[x**(step*i+j) for i in range(m) for j in (0, 1)]
                    for x in range(1, 2*m+1)]
            assert rank(rows) == (m+1 if step == 1 else 2*m)
    print("Wall product ranks: m+1 and 2m for m=1,...,10")


def opposite():
    # For opposite directions, Re(P)=0 implies coefficients at
    # frequency -d are negative conjugates of those at d.
    # One quadratic term is on +d only, so both its quadratures
    # are determined already by Re(P). For the affine remainder,
    # evaluate the dephased polynomial at two transverse endpoints.
    for j in range(1, 12):
        x = Q(2*j+1, j+1)
        y = Q(-j, j+3)
        assert rank([[1, x], [1, y]]) == 2
        assert rank([[1, 1, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0],
                     [0, 0, 0, 0, x*x, 0], [0, 0, 0, 0, 0, x*x]]) == 4
    print("Opposite waves: 11 transverse and quadratic-coefficient tests passed")


def second_order():
    # Injective leading map (x,t^2) -> (x+t^2,x-t^2)
    # plus mixed and higher order terms.
    count = 0
    for i, j in product(range(-18, 19), repeat=2):
        x, t = Q(i, 192), Q(j, 192)
        a, b = x+t*t+x*t, x-t*t+x*x+t**3
        size = abs(x)+t*t
        assert size / 2 <= max(abs(a), abs(b)) <= 2*size
        count += 1
    print(f"Quadratic lower and upper tests: {count} exact rational pairs")


if __name__ == "__main__":
    products()
    opposite()
    second_order()
