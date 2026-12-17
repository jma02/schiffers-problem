"""Finite exact checks for the two comparisons on a compact double."""
from math import comb
from fractions import Fraction as F


def rank(rows):
    a = [list(map(F, row)) for row in rows]
    i = 0
    for j in range(len(a[0])):
        pivot = next((p for p in range(i, len(a)) if a[p][j]), None)
        if pivot is None:
            continue
        a[i], a[pivot] = a[pivot], a[i]
        for p in range(i+1, len(a)):
            if a[p][j]:
                factor = a[p][j]/a[i][j]
                a[p] = [x-factor*y for x, y in zip(a[p], a[i])]
        i += 1
    return i


def tests():
    for g in range(1, 501):
        d, m = 20*(g+1), 24*(g+1)
        n = d-2*g
        assert 2*n > d > n and 2*d-2*m < 0
        cost = (m//2)*(m//2+1)
        assert 2*cost < (d-g+1)**2
        assert cost == sum(m-2*j for j in range(m//2))
    for n in range(3, 20):
        for d in range(n+1, 2*n):
            for h in range(1, 22):
                for v in range(h):
                    assert -n*v-(d*(h-v)-2*n*h) == (2*n-d)*h+(d-n)*v > 0
    print("Dimension and height checks passed")

    # Smooth cubic y^2 = 1 - x + x^3 with R the point at infinity.
    # Pole orders of 1,x,x^2,x^3,x^4,y,xy,x^2 y are 0,2,4,6,8,3,5,7.
    assert 4*(-1)**3+27 != 0
    m = 10
    def basis(sign):
        y = [F(sign)]
        for j in range(1, m):
            val = {1:-1, 3:1}.get(j, 0)
            y.append((val-sum(y[i]*y[j-i] for i in range(1, j)))/(2*y[0]))
        for j in range(m):
            assert sum(y[i]*y[j-i] for i in range(j+1)) == {0:1,1:-1,3:1}.get(j,0)
        return [[int(i == j) for j in range(m)] for i in range(5)] + [
            [F(0)]*i + y[:m-i] for i in range(3)]

    rows = []
    for sign in (1, -1):
        b = basis(sign)
        jets = list(zip(*b))
        assert rank(jets[:6]) == 6 and rank(jets[:7]) == 7
        assert rank(jets[:6]+[tuple(int(j == 4) for j in range(8))]) == 7
        for j in range(m//2):
            for i in range(m-2*j):
                # coefficient of X^i Z^j in f(X)g(X+Z), factors
                # reversed at the second point
                rows.append([sum(f[i-k]*g[k+j]*comb(k+j,j) for k in range(i+1))
                             for a in b for c in b
                             for f,g in [(a,c) if sign == 1 else (c,a)]])
    r = rank(rows)
    assert len(rows) == 60 and 0 < r <= 60 < 64
    print("Cubic jet matrix: 60 x 64, rank", r, "nullity", 64-r)


if __name__ == "__main__":
    tests()
