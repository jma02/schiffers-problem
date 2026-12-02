"""Two explicit moment witnesses for the illuminated semicircle at the disk doublet."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path[:0] = [str(directory), str(directory.parent)]
from disk_equator import I
from disk_exterior import hankel_box

trace = import_module("162-trace")
hankel = import_module("164-hankel")
PI = I(*(F(v, hankel.SCALE) for v in hankel.PI))
ORDERS = [0, *range(2, 13)]
# Coefficients of two cosine polynomials, each in units of 2^-16.
WEIGHTS = [
    [-302512360, 1190092400, 1708507943, 876675162, -821383377, -2265782281,
     -2686341368, -2145996446, -1242139177, -515370996, -141310736, -19858888],
    [14433556804, -69863526317, -141970185906, -180789087112, -173840960078,
     -133420514607, -83064372510, -41754597631, -16558052023, -4930422441,
     -994612873, -103682602],
]


def half_moment(n):
    n = abs(n)
    if n == 0:
        return I(F(1, 2))
    return I((0, 1, 0, -1)[n % 4]) / (n * PI)


def cosine_product(m, n):
    return (half_moment(m + n) + half_moment(m - n)) * F(1, 2)


def disk_coefficients():
    lo, hi = F("3.8317059702075"), F("3.8317059702076")
    assert trace.j_interval(1, lo)[0] > 0 > trace.j_interval(1, hi)[1]
    # The first positive zero is > pi and successive zeros are > pi apart.
    j, y = hankel_box(lo, hi)
    r = I(lo, hi)
    for n in range(len(j) - 1, 30):
        for seq in (j, y):
            seq.append(2 * n * seq[-1] / r - seq[-2])
    coeff = []
    for n, (jn, yn) in enumerate(zip(j, y)):
        scale = I(-2) / (PI * (jn.sq() + yn.sq()))
        re, im = scale * yn, scale * jn
        coeff.append(((re, im), (-im, re), (-re, -im), (im, -re))[n % 4])
    assert y[-1].hi < y[-2].lo and y[-2].hi < 0
    # From order 30, -Y_(n+1) >= (2n/r - 1)(-Y_n) >= 14(-Y_n).
    tail = (I(4) / (13 * PI * (-y[-1]))).hi
    return coeff, I(-tail, tail)


def run():
    trace.verify_constants()
    coeff, error = disk_coefficients()
    observed = []
    for m in ORDERS:
        row = []
        for phase in range(2):
            value = sum(
                (1 if n == 0 else 2) * b[phase] * cosine_product(m, n)
                for n, b in enumerate(coeff)
            )
            row.append(value + error)
        observed.append(row)

    hidden = [
        [I(1 if m == 0 else F(1, 2)) * int(m == n) - cosine_product(m, n)
         for n in ORDERS]
        for m in ORDERS
    ]
    weights = [[F(v, 2**16) for v in row] for row in WEIGHTS]
    loads = [[sum(w * b[phase] for w, b in zip(row, observed)) for phase in range(2)]
             for row in weights]
    gram = [[sum(w * z * hidden[i][j] for i, w in enumerate(row)
                 for j, z in enumerate(other)) for other in weights] for row in weights]
    bound = F(1001, 1000)
    assert all(gram[i][i].hi + gram[i][1-i].mag() < bound for i in range(2))
    diag = [row[0].sq() + row[1].sq() for row in loads]
    cross = sum(v * w for v, w in zip(*loads))
    cut = bound * 10000**2
    assert min(v.lo for v in diag) > cut
    assert ((diag[0] - cut) * (diag[1] - cut) - cross.sq()).lo > 0
    assert diag[1].lo > bound * 380000**2
    print("Through angular order 12 the smaller minimum singular value exceeds 10,000")
    print("and the larger exceeds 380,000 (normalized angle, R=1).")


if __name__ == "__main__":
    run()
