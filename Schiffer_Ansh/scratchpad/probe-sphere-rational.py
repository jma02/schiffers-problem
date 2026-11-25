"""Exact rational sign certificate for k=1, sphere 19/8 at (1,0,2), probe R=187/40."""
from fractions import Fraction as F
from math import factorial, prod


a, R = F(19, 8), F(187, 40)
L, J, E, Q = 21, 26, 60, 25
ZERO = F(0)


def rounded(x, digits):
    d = 10**digits
    return F(round(x*d), d)


def trig(x):
    ev, od = [], []
    for q in range(121):
        val = x**q / factorial(q) * (-1)**(q//2)
        (od if q % 2 else ev).append(val)
    assert x**121/factorial(121) < F(1, 10**112)
    return rounded(sum(ev), 105), rounded(sum(od), 105)


def regular(l, x):
    term = x**l / prod(range(1, 2*l+2, 2))
    total = term
    for q in range(1, 100):
        term *= -x*x/(2*q*(2*l+2*q+1))
        total += term
    assert abs(term) < F(1, 10**120)
    return rounded(total, 100)


def spherical(l, x):
    co, si = trig(x)
    prev, curr = -co/x, -co/x**2-si/x
    error_prev, error_curr = F(1, 10**104), F(2, 10**104)
    for n in range(1, l):
        prev, curr = curr, (2*n+1)*curr/x-prev
        error_prev, error_curr = error_curr, (2*n+1)*error_curr/x+error_prev
    assert max(error_prev, error_curr) < F(1, 10**75)
    return regular(l, x), rounded(curr if l else prev, 90)


def product(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def rotate(x, power):
    real, imag = x
    return [(real, imag), (-imag, real), (-real, -imag), (imag, -real)][power % 4]


def legendre(max_order):
    polynomials = [[F(1)], [ZERO, F(1)]]
    for n in range(1, max_order):
        p = [ZERO] + [(2*n+1)*x/(n+1) for x in polynomials[n]]
        for j, x in enumerate(polynomials[n-1]):
            p[j] -= n*x/(n+1)
        polynomials.append(p)
    return polynomials


def angular_polynomial(polynomials):
    # F_site(z) times exp(2i) times the polynomial truncation of exp(-2iz).
    data = [[ZERO, ZERO] for _ in range(J+1)]
    co, si = trig(F(2))
    for l in range(J+1):
        j, y = spherical(l, a)
        assert j*j+y*y > F(1, 10)
        amp = (rounded(j*y/(j*j+y*y), 65), rounded(j*j/(j*j+y*y), 65))
        real, imag = product(amp, (co, si))
        for k, v in enumerate(polynomials[l]):
            data[k][0] += (2*l+1)*v*real
            data[k][1] += (2*l+1)*v*imag
    out = [[ZERO, ZERO] for _ in range(J+E+1)]
    for h in range(E+1):
        factor = rotate((F(2**h, factorial(h)), ZERO), -h)
        for j, v in enumerate(data):
            real, imag = product(factor, v)
            out[j+h][0] += real
            out[j+h][1] += imag
    # Replace coefficients by short rationals. Absolute error on [-1,1]
    # is bounded by their count times the individual rounding tolerance.
    return [[rounded(u, 60), rounded(v, 60)] for u, v in out]


def moments(poly, m):
    # The exact mean of z^h(1-z²)^p over [-1,1].
    degree = len(poly)+L
    beta = []
    for h in range(degree):
        vals = [F(1, h+1) if h % 2 == 0 else ZERO]
        for p in range(m+Q):
            vals.append(vals[-1]*2*(p+1)/(h+2*p+3))
        beta.append(vals)
    terms = [F((-1)**q, 2**(m+2*q)*factorial(q)*factorial(m+q)) for q in range(Q+1)]
    kernel = [sum(term*b[m+q] for q, term in enumerate(terms)) for b in beta]
    result = []
    for t in range(L-m+1):
        result.append(tuple(sum(v[i]*kernel[j+t] for j, v in enumerate(poly)) for i in [0, 1]))
    return result


def finite_matrix():
    polynomials = legendre(J)
    poly = angular_polynomial(polynomials)
    ratios = []
    for l in range(L+1):
        j, y = spherical(l, R)
        assert abs(j) > F(1, 10**16)
        assert abs(y/j) < 10**28
        ratios.append(rounded(y/j, 65))
    mat = [[ZERO, ZERO], [ZERO, ZERO]]
    for m in range(L+1):
        moments_m = moments(poly, m)
        for l in range(m, L+1):
            p = polynomials[l]
            coeff = tuple(
                sum(p[j]*F(factorial(j), factorial(j-m))*moments_m[j-m][i]
                    for j in range(m, l+1)) for i in [0, 1])
            outgoing = rotate(tuple(rounded(v, 60) for v in coeff), m+l+1)
            incident = rotate((F(m == 0), ZERO), l)
            tau = product((F(1), ratios[l]), outgoing)
            d = rotate(outgoing, 1)
            w = F((2*l+1)*(1+(m != 0))*factorial(l-m), factorial(l+m))
            for i in [0, 1]:
                for j in [0, 1]:
                    mat[i][j] += w*(incident[i]+tau[i])*d[j]
    return mat


def tail_bound():
    assert sum(R**q/factorial(q) for q in range(51))+2*R**51/factorial(51) < 108
    term, density_sq = F(1), F(1)
    for l in range(1, 35):
        term *= a*a/(2*l-1)
        density_sq += (2*l+1)*term**2
    # The remaining squared-density terms have ratio below 1/2.
    density_sq += 2*73*(term*a*a/69)**2
    assert (F(6, 5)*a)**2*density_sq < 160**2
    tau = F(3237, 1000)
    q = (tau/R)**2
    hankel_tail = F(108*160**2, 1)/(R*(1-R**2/(2*(2*L+5))))*q**(L+1)/(1-q)
    term = 160*tau**(L+1)/prod(range(1, 2*L+2, 2))
    upper = hankel_tail + 2*term
    assert upper < F(141, 1000)
    return float(upper)


if __name__ == '__main__':
    matrix = finite_matrix()
    for row in matrix:
        print([float(x) for x in row])
    assert matrix[0][0] < F(-18, 10) and matrix[1][1] < F(-98, 100)
    assert max(abs(matrix[0][1]), abs(matrix[1][0])) < F(57, 100)
    print('Harmonic tail operator norm at most', tail_bound(), 'before 1e-9 finite approximation error.')
