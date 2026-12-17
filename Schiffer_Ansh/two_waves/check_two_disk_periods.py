"""Finite and symbolic checks for the two-disk period argument. Requires SymPy."""
import sympy as sp


def matrices():
    d, r, R = sp.symbols("d r R", positive=True)
    first = sp.Matrix([[0, r*r], [1, 0]])
    second = sp.Matrix([[d, R*R-d*d], [1, -d]])
    M = second*first
    assert M.det().expand() == r*r*R*R
    assert M.trace() == r*r+R*R-d*d
    assert (M*first*second).applyfunc(sp.expand) == r*r*R*R*sp.eye(2)
    for dist in (4, 6, 12):
        t = 2-dist**2
        a = (t+sp.sqrt(t*t-4))/2
        b = (t-sp.sqrt(t*t-4))/2
        assert 0 < a/b < 1
        assert sp.simplify((a/b)*(b/a)-1) == 0


def coefficients():
    x, D, v, H, a, L, J = sp.symbols("x D v H a L J")
    y = x/(a+D*x+L*x**2)
    avg = 2*v*y**2+H*y**3+J*y**4
    coef = sp.series(avg, x, 0, 5).removeO().expand().coeff(x, 4)
    assert sp.cancel((a**4*coef).subs(D, H/(4*v)) -
                     (J-3*H**2/(8*v)-4*v*a*L)) == 0
    for order in (1, 2, 4, 8):
        f = 3+x**order/(1-x)
        g = x*sp.diff(f, x)
        for target in (g, g*g):
            ratio = sp.cancel(target/(f-3))
            assert sp.cancel(sp.diff(ratio, x)) != 0
    y1, y2, y3 = sp.symbols("y1 y2 y3")
    mat = sp.Matrix([[1, z, z**2] for z in (y1, y2, y3)])
    assert sp.expand(mat.det()-(y2-y1)*(y3-y1)*(y3-y2)) == 0


def indices():
    for first in (1, 2):
        for orientation in (-1, 1):
            counts = [0]
            for n in range(101):
                label = first if n % 2 == 0 else 3-first
                jump = orientation*(-1)**n if label == 1 else 0
                counts.append(counts[-1]+jump)
            for n in range(100):
                assert counts[n+2]-counts[n] == orientation*(3-2*first)
    # The zero set of (s^2-t^3)(s^3-t^2) on the geometric grid.
    support = [(5, 0), (2, 2), (3, 3), (0, 5)]
    minimal = [(i, j) for i, j in support if not any(
        a <= i and b <= j and (a, b) != (i, j) for a, b in support)]
    assert (3, 3) not in minimal
    for n in range(1, 60):
        for m in range(1, 60):
            weights = sorted(a*n+b*m for a, b in minimal)
            assert (weights[0] == weights[1]) == (2*n == 3*m or 3*n == 2*m)


if __name__ == "__main__":
    matrices()
    coefficients()
    indices()
    print("Passed: inverse compositions, contractions, fourth coefficient, interpolation, lengths and periods.")
