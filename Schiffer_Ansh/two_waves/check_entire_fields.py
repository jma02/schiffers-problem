"""Checks for four-measured-patterns-and-entire-fields.md.
Finite angular vectors are algebraic examples, not scattering data.
Uses only the standard library.
"""
from cmath import exp
from math import pi, sin


def rank(columns):
    rows = [list(row) for row in zip(*columns)]
    r = 0
    for j in range(len(columns)):
        if r == len(rows):
            break
        k = max(range(r, len(rows)), key=lambda t: abs(rows[t][j]))
        if abs(rows[k][j]) < 1e-10:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        for i in range(r + 1, len(rows)):
            z = rows[i][j] / rows[r][j]
            rows[i] = [x - z*y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def j_action(f):
    m = len(f) // 2
    return tuple(z.conjugate() for z in f[m:] + f[:m])


def check_real_ranks():
    f = (1, 1j, 0, 0, 0, 0)
    h = (0, 0, 1, 0, 0, 0)
    fixed = (2j, 1, -1j, -2j, 1, 1j)
    assert j_action(fixed) == fixed
    for a, b, expected in ((f, h, 4), (fixed, h, 3),
                           (tuple(x + 1j*y for x, y in zip(h, fixed)), h, 3)):
        measured = [a, b, j_action(a), j_action(b)]
        r = rank(measured)
        assert r == expected
        cols = []
        for v in (a, b):
            for phase in (1, 1j):
                z = tuple(phase*x for x in v)
                diff = [x-y for x, y in zip(z, j_action(z))]
                cols.append([u.real for u in diff] + [u.imag for u in diff])
        assert 4-rank(cols) == 4-r
    print("Angular rank and dimension of the real fixed space verified")


def check_rays():
    trials = 0
    for m in range(1, 23):
        for exponent in range(1, 4*m+1):
            # A coefficient real on w>0 stays real on the next ray
            # exactly when the exponent is a multiple of m.
            assert (abs(sin(pi*exponent/m)) < 1e-10) == (exponent % m == 0)
            trials += 1
    print(trials, "positive-power tests on lifted rays")


def check_group():
    # A group with equal axial projection can hide its first q-1
    # Taylor coefficients. The distinct transverse frequencies separate it.
    for q in range(2, 9):
        beta = [-0.8 + 1.6*j/(q-1) for j in range(q)]
        columns = [[b**i for i in range(q)] for b in beta]
        assert rank(columns) == q
        assert rank([col[:-1] for col in columns]) == q-1
    # A two-term standing sum on a curved branch first splits at order s^-1/2.
    for s in (100, 10000, 1000000):
        u = exp(1j*s**(-0.5)) - exp(-1j*s**(-0.5))
        assert abs(s**0.5*u - 2j) < 0.34/s
    print("Grouped frequencies, Vandermonde ranks and first curved term verified")


if __name__ == "__main__":
    check_real_ranks()
    check_rays()
    check_group()
