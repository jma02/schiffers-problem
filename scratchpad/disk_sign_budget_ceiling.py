"""Exact rational and fixed-point certificate for the disk conormal at kR=64."""

from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys

reference = Path(__file__).resolve().parents[1] / "Schiffer_Ansh" / "scratchpad"
sys.path.insert(0, str(reference))
from winding_bessel import add, constants, mul, radius, scale

DEGREE = 140
UNIT = 1 << 176


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def enclose(a):
    return floor(UNIT * a[0]), ceil(UNIT * a[1])


def initial_bessel():
    """Compute J0, Y0, J1, Y1 at x=64, in multiples of 1/UNIT."""
    two_over_pi, gamma_plus_log128 = constants()
    # log(2) = 2 atanh(1/3); successive terms decrease by a factor < 1/9.
    log2 = sum(F(2, (2*m+1)*3**(2*m+1)) for m in range(80))
    ell = add(gamma_plus_log128, scale((log2, log2 + F(3, 3**161)), -2))
    j = term = F(1)
    dj = harmonic = s = ds = F(0)
    for m in range(1, 201):
        harmonic += F(1, m)
        term *= F(-1024, m*m)
        derivative = term * F(m, 32)
        j += term
        dj += derivative
        s -= harmonic * term
        ds -= harmonic * derivative
    # For m >= 201 the ratio of m^2 times the absolute terms is < 1/20.
    # The m^2 envelope covers one harmonic factor and one derivative factor.
    error = 2 * abs(term) * 1024
    j, dj, s, ds = (radius(v, error) for v in (j, dj, s, ds))
    y = mul(two_over_pi, add(mul(ell, j), s))
    dy = mul(two_over_pi, add(add(scale(j, F(1, 64)), mul(ell, dj)), ds))
    return (enclose(j), enclose(y)), (enclose(scale(dj, -1)), enclose(scale(dy, -1)))


def inverse_hankel(j, y):
    # Materialize rational rectangles only for the scalar divisions.
    j, y = [tuple(F(t, UNIT) for t in value) for value in (j, y)]
    def square(pair):
        lo, hi = pair
        return max(0, lo, -hi)**2, max(abs(lo), abs(hi))**2
    lo, hi = add(square(j), square(y))
    assert lo > 0
    inv = 1 / hi, 1 / lo
    return mul(j, inv), scale(mul(y, inv), -1)


def chebyshev_coefficients():
    modes = list(initial_bessel())
    for n in range(1, DEGREE):
        pair = []
        for (lo, hi), (prev_lo, prev_hi) in zip(modes[-1], modes[-2]):
            pair.append((n*lo//32 - prev_hi, -(-n*hi//32) - prev_lo))
        modes.append(pair)
    # J_56 is positive near zero, so a positive order-56 zero is below 64.
    assert modes[56][0][1] < 0
    real, imag = [], []
    q_error = slope_error = 0
    for n, (j, y) in enumerate(modes):
        re, im = inverse_hankel(j, y)
        for _ in range(n % 4):
            re, im = scale(im, -1), re
        errors = []
        for pair, target in ((re, real), (im, imag)):
            a, b = enclose(scale(pair, 2 if n else 1))
            midpoint = (a+b)//2
            errors.append(max(b-midpoint, midpoint-a))
            target.append(midpoint)
        q_error += max(errors)
        slope_error += 2*n*n*max(errors)
    prev_y, last_y = modes[-2][1], modes[-1][1]
    assert prev_y[1] < 0 and -last_y[1] >= -2*prev_y[0]
    assert F(DEGREE, 32) - F(1, 2) > 2
    # The recurrence now doubles |Y_n| at each step. In t=(z+1)/2
    # the derivative of T_n(z) is bounded by 2n^2.
    tail = ceil(F(2*UNIT**2, -last_y[1]))
    q_error += tail
    slope_error += 2*(DEGREE**2 + 4*DEGREE + 6)*tail
    return real, imag, q_error, slope_error


def bessel_j_sign(order, x):
    # Omit the strictly positive factor (x/2)^order / order!.
    term = total = F(1)
    z = F(x*x, 4)
    for m in range(1, 201):
        term *= -z / (m*(order+m))
        total += term
    next_term = term * -z / (201*(order+201))
    assert z < 201*(order+201)
    return sign((min(total, total + next_term), max(total, total + next_term)))


def bernstein_coefficients(real, imag):
    """Convert T_n(2t-1) to the degree-DEGREE Bernstein basis."""
    degree = len(real)-1
    binomial = [[comb(n, j) for j in range(n+1)] for n in range(2*degree+1)]
    out = [[], []]
    for k in range(degree+1):
        weights = []
        for n in range(degree+1):
            weights.append(sum((-1)**(n-j) * binomial[2*n][2*j]
                               * binomial[degree-n][k-j]
                               for j in range(max(0, k+n-degree), min(n, k)+1)))
        for values, result in zip((real, imag), out):
            result.append(sum(w*c for w, c in zip(weights, values)) // binomial[degree][k])
    return out


def halve(controls):
    left, right = [], []
    while len(controls) > 1:
        left.append(controls[0])
        right.append(controls[-1])
        controls = [(a+b)//2 for a, b in zip(controls, controls[1:])]
    return left + controls, controls + right[::-1]


def span(values, error):
    return min(values)-error, max(values)+error


def sign(pair):
    return 1 if pair[0] > 0 else -1 if pair[1] < 0 else 0


def check():
    re, im, q_error, slope_error = chebyshev_coefficients()
    real, imag = bernstein_coefficients(re, im)
    assert real[0] > q_error+1 and imag[0] < -(q_error+1)
    assert real[-1] > q_error+1 and imag[-1] > q_error+1
    for order, last_sign in ((54,-1), (55,-1), (56,-1), (57,1)):
        for x in range(order, 64, 3):
            # Order 54 already has its first root between 60 and 63.
            expected = -1 if order == 54 and x == 63 else 1
            assert bessel_j_sign(order, x) == expected
        assert bessel_j_sign(order, 64) == last_sign
    for order, tick in ((54,9576), (55,9738), (56,9901)):
        assert bessel_j_sign(order, F(64*tick, 10000)) == 1
        assert bessel_j_sign(order, F(64*(tick+1), 10000)) == -1
    stack = [(real, imag, 0)]
    roots = cells = max_depth = 0
    while stack:
        real, imag, depth = stack.pop()
        assert depth < 24, "unresolved enclosure"
        # The basis conversion costs <=1 fixed-point unit. Each subdivision
        # level averages with downward rounding at most DEGREE times.
        control_error = 1 + depth*DEGREE
        q_bound = control_error + q_error
        slope_factor = DEGREE * 2**depth
        slope_bound = 2*control_error*slope_factor + slope_error
        def slope(controls):
            return span([slope_factor*(b-a) for a,b in zip(controls, controls[1:])],
                        slope_bound)
        r, i = span(real, q_bound), span(imag, q_bound)
        dr, di = slope(real), slope(imag)
        determinant_lo = mul(r, di)[0] - mul(i, dr)[1]
        left, right = [sign((v-q_bound, v+q_bound)) for v in (real[0], real[-1])]
        if determinant_lo > 0 and (sign(r) or (sign(dr) and left and right)):
            # Monotone real part can have precisely one root when its two
            # endpoint signs differ. A strict interval sign excludes all roots.
            roots += left*right < 0
            cells += 1
            max_depth = max(max_depth, depth)
        else:
            real_halves, imag_halves = halve(real), halve(imag)
            stack.extend((a,b,depth+1) for a,b in zip(real_halves, imag_halves))
    assert roots == 54
    print("positive phase derivative on", cells, "Bernstein cells; maximum depth", max_depth)
    print("real-part roots on the open semicircle:", roots)
    print("maximum cyclic alternating samples over all phases:", 2*(roots+1))


if __name__ == "__main__":
    check()
