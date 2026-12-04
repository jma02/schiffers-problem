"""Check the index, simplicity, and frequency of the first transverse ellipse mode.

The physical semiaxes are 1 and 1/2. Integration below is on the unit
disk after an affine change of coordinates; its constant Jacobian cancels.
Only the optional trial search uses NumPy. The certificates use Fractions.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from sys import argv


@lru_cache(None)
def moment(i, j):
    if i % 2 or j % 2:
        return F(0)
    a, b = i // 2, j // 2
    return F(factorial(2*a)*factorial(2*b),
             4**(a+b)*factorial(a)*factorial(b)*factorial(a+b+1))


def inner(p, q):
    return sum(x*y*moment(i+k, j+l)
               for (i, j), x in p.items() for (k, l), y in q.items())


def add_scaled(p, q, c):
    for ij, value in q.items():
        p[ij] = p.get(ij, 0) + c*value
    return p


def derivative(p, axis):
    return {(i-(axis == 0), j-(axis == 1)): n*x
            for (i, j), x in p.items() if (n := (i, j)[axis]) > 0}


def operator(p):
    lap = {}
    for axis, c in [(0, -1), (1, -4)]:
        add_scaled(lap, derivative(derivative(p, axis), axis), c)
    return lap


def basis(i, j):
    return {(i, j): 1, (i+2, j): -1, (i, j+2): -1}


def inertia(matrix):
    """Exact symmetric elimination; the chosen matrix has no zero pivot."""
    a = [row.copy() for row in matrix]
    signs = []
    for i, row in enumerate(a):
        pivot = row[i]
        assert pivot != 0
        signs.append(1 if pivot > 0 else -1)
        for j in range(i+1, len(a)):
            ratio = a[j][i] / pivot
            for l in range(i+1, len(a)):
                a[j][l] -= ratio*row[l]
    return signs


def even_count():
    polys = [basis(i, j) for i in range(5) for j in range(0, 5-i, 2)]
    mat = [[inner(operator(p), q) - 41*inner(p, q) for q in polys] for p in polys]
    signs = inertia(mat)
    assert signs.count(-1) == 3
    print("even sector trial inertia at 41:", signs)


def odd_powers(degree):
    return [(i, j) for i in range(0, degree+1, 2) for j in range(1, degree+1-i, 2)]


def search(degree):
    import numpy as np
    polys = [basis(i, j) for i, j in odd_powers(degree)]
    mass = np.array([[float(inner(p, q)) for q in polys] for p in polys])
    energy = np.array([[float(inner(operator(p), q)) for q in polys] for p in polys])
    chol = np.linalg.cholesky(mass)
    temp = np.linalg.solve(chol, energy)
    a = np.linalg.solve(chol, temp.T)
    _, ev = np.linalg.eigh((a+a.T)/2)
    params = np.linalg.solve(chol.T, ev[:, 0])
    return [int(round(x/params[0]*10**9)) for x in params]


def trial(degree, coeffs):
    p = {}
    powers = odd_powers(degree)
    assert len(powers) == len(coeffs)
    for (i, j), c in zip(powers, coeffs):
        add_scaled(p, basis(i, j), c)
    lp = operator(p)
    norm = inner(p, p)
    ray = inner(p, lp) / norm
    res = add_scaled(lp.copy(), p, -ray)
    variance = inner(res, res) / norm
    # The second eigenvalue of the Dirichlet half ellipse is >=5*pi^2>49.
    assert ray < 49
    lo = ray - variance / (49-ray)
    print("Temple lower and Rayleigh upper for k^2:", float(lo), float(ray))
    print("wavenumber enclosure (reporting floats):", float(lo)**.5, float(ray)**.5)
    return lo, ray


if __name__ == "__main__":
    even_count()
    if len(argv) > 1:
        degree = int(argv[1])
        coeffs = search(degree)
        print("trial coefficients:", coeffs)
        trial(degree, coeffs)
    else:
        coeffs = [
            1000000000, -696546037, 197506120, -31387926, 3178315, -193680,
            -2114510534, 1248484751, -306115549, 41815748, -3102303,
            1947220206, -984723534, 204242716, -19734816, -1043113543,
            438531766, -62270054, 348756970, -97378424, -60273558,
        ]
        lo, hi = trial(11, coeffs)
        assert F("6.85176334")**2 < lo and hi < F("6.85176341")**2
