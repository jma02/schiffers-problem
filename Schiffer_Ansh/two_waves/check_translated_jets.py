"""Checks for quadratic-prescribed-directions.md. Requires mpmath."""
from fractions import Fraction as Q
from math import comb, factorial
import mpmath as mp

mp.mp.dps = 80


def interpolation(m):
    coeff = [Q((-1)**h*(h+1), h+2) for h in range(2*m+1)]
    values = []
    for l in range(2*m, 4*m+1):
        f = sum(c*Q(m**(l+m-h), factorial(l+m-h)) for h, c in enumerate(coeff))
        values.append(f*Q(factorial(l+m), m**(l+m)))

    def interpolate(x):
        result = 0
        for j, v in enumerate(values):
            term = v
            for k in range(len(values)):
                if j != k:
                    term *= Q(x-3*m-k, j-k)
            result += term
        return result

    samples = [interpolate(x) for x in range(2*m+1)]
    for h, c in enumerate(coeff):
        assert samples[0]*Q(m**h, factorial(h)) == c
        samples = [b-a for a, b in zip(samples, samples[1:])]


def translation():
    m = 5
    r = mp.mpf("2.4")
    lam = 2*m/r
    alpha = r*r/(4*m)
    jrange = range(-m, m+1)
    for sign in (1, -1):
        v = {j: mp.mpc(2*j-1, j*j+2) for j in jrange}
        pol = {j: v[sign*j]*lam**(j-abs(j)) for j in jrange}
        if sign == -1:
            pol = {j: a*(-1)**j for j, a in pol.items()}

        def g(l):
            return (-1)**(l if sign == -1 else 0)*sum(
                v[j]*lam**(l-abs(j))*mp.besselj(sign*l-j, r) for j in jrange)

        gs = {l: g(l) for l in range(2*m, 4*m+121)}
        for l in range(2*m, 4*m+1):
            f = sum(pol[j]*m**(l-j)/factorial(l-j) for j in jrange)
            recovered = sum(gs[l+h]*alpha**h/factorial(h) for h in range(121))
            assert abs(f-recovered) < mp.mpf("1e-65")

    # Direct translation for a real plane wave.
    angle = mp.mpf("0.742")
    node = mp.j*mp.exp(-mp.j*angle)
    for j in jrange:
        left = mp.exp(mp.j*r*mp.cos(angle))*node**j
        right = sum(mp.besselj(l-j, r)*node**l for l in range(-100, 101))
        assert abs(left-right) < mp.mpf("1e-65")


def moments():
    n = 5
    nodes = [mp.exp(mp.j*mp.mpf("0.001")*i) for i in range(2*n+1)]
    mat = mp.matrix([[x**j for x in nodes] for j in range(-n, n+1)])
    vals = mp.matrix([(-1)**j for j in range(-n, n+1)])
    weights = mp.lu_solve(mat, vals)
    for j in range(-26, 27):
        val = sum(w*x**j for w, x in zip(weights, nodes))
        if abs(j) <= n:
            assert abs(val-(-1)**j) < mp.mpf("1e-40")
        else:
            s = abs(j)+n
            q = 2*n+1
            assert abs(val) <= 1+2**q*comb(s, q)


if __name__ == "__main__":
    for m in (1, 2, 5, 10):
        interpolation(m)
    translation()
    moments()
    for N in (1, 13, 65536):
        assert (2*(2*N+1)+1)-(2*N+1) > 2*N+1
    print("Factorial interpolation, both translation blocks, clustered moments and dimensions passed.")
