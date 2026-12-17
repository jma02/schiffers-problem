"""Exact fixed-angle checks for the circular-track argument."""
from itertools import product
from sympy import diff, factorial, series, symbols, simplify, cosh, log


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def check_rows():
    # After rotation a rank-two projection has columns A1,D1,A20,D20.
    # Test all three cases for the two A columns, including angles
    # where the two cosine projections both vanish.
    cases = [0, 0, 0]
    for t in product((-1, 0, 1), repeat=8):
        cols = list(zip(t[:4], t[4:]))
        if not any(det(u, v) for u in cols for v in cols):
            continue
        a, b, c, d = cols
        if det(a, c):
            cases[2] += 1
            continue
        if any(a) or any(c):
            cases[1] += 1
            u = a if any(a) else c
            assert not det(u, a) and not det(u, c)
        else:
            cases[0] += 1
            u = (1, 0)
        # With ell=det(u, .), the coefficients of the sinh terms
        # cannot both be zero, and the orders have distinct cubes.
        assert det(u, b) or det(u, d)
        assert det((1, 1), (20, 20**3)) != 0
    assert all(cases)
    print("Fixed-angle projections by cosine rank 0,1,2:", cases)


def check_expansion():
    y, b, j = symbols("y b j", positive=True)
    # Z(b)=0, Z'(b)=1. Solve the Bessel ODE at b and differentiate.
    t = b+y
    z2 = -1/b
    z3 = -z2/b+1/b**2-(1-j**2/b**2)
    z = y + z2*y**2/2 + z3*y**3/factorial(3)
    ode = diff(z, y, 2)+diff(z, y)/t+(1-j**2/t**2)*z
    assert simplify(ode.subs(y, 0)) == 0
    assert simplify(diff(ode, y).subs(y, 0)) == 0
    coeff = series(z/cosh(j*log(1+y/b)), y, 0, 4).coeff(y, 3)
    assert simplify(coeff-((2-2*j**2)/b**2-1)/6) == 0
    assert simplify(coeff.subs(j, 1)-coeff.subs(j, 20)) == 133/b**2
    print("Cubic difference for orders 1 and 20 is 133/b^2")


if __name__ == "__main__":
    check_rows()
    check_expansion()
