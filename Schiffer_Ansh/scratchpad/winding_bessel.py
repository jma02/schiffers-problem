"""Validated real J0, Y0, J1, Y1 on 0.4 <= t <= 18 (IEEE nearest binary64).

bessel(lo, hi) returns (J0_pair, Y0_pair, J1_pair, Y1_pair). Each pair
encloses all values on the input interval, elementwise. Rational tables are
generated once using traceable power series, Euler--Maclaurin and Decimal.ln.
The single real argument objects accepted here are numbers or NumPy arrays.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache

import numpy as np


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(a, x):
    lo, hi = a[0] * x, a[1] * x
    return (lo, hi) if x >= 0 else (hi, lo)


def mul(a, b):
    products = [x * y for x in a for y in b]
    return min(products), max(products)


def radius(x, err):
    return x - err, x + err


def atan_reciprocal(n):
    # Alternating series at a positive argument.
    total = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(36))
    return total, total + F(1, 73*n**73)


@lru_cache(maxsize=1)
def constants():
    pi_lo, pi_hi = add(scale(atan_reciprocal(5), 16),
                       scale(atan_reciprocal(239), -4))
    # gamma + log(m), m=128. The first omitted Euler--Maclaurin term
    # for harmonic numbers bounds the remainder in absolute value.
    m = 128
    b = [F(1, 6), -F(1, 30), F(1, 42), -F(1, 30), F(5, 66),
         -F(691, 2730), F(7, 6), -F(3617, 510), F(43867, 798)]
    total = sum(F(1, j) for j in range(1, m+1)) - F(1, 2*m)
    total += sum(bb / (2*j*m**(2*j)) for j, bb in enumerate(b[:-1], 1))
    return (2/pi_hi, 2/pi_lo), radius(total, b[-1] / (18*m**18))


def initial_pairs(t):
    two_pi, gamma_log_m = constants()
    with localcontext() as ctx:
        ctx.prec = 70
        # t/256 is dyadic and its decimal expansion terminates well
        # inside this precision. Decimal.ln is correctly rounded.
        arg = Decimal(t.numerator) / Decimal(t.denominator * 256)
        ell = arg.ln()
        log_pair = F(ell.next_minus()), F(ell.next_plus())
    ell_pair = add(log_pair, gamma_log_m)  # log(t/2) + gamma
    z = t*t/4
    j = term = F(1)
    jp = s = sp = hm = F(0)
    for n in range(1, 65):
        hm += F(1, n)
        term *= -z/(n*n)
        deriv = 2*n*term/t
        j += term
        jp += deriv
        s -= hm*term
        sp -= hm*deriv
    # After n=64 all absolute ratios, including for H_n times the
    # differentiated term, are < 1/20 for z<=81. Also H_65 < 65.
    next_term = abs(term) * z/(65*65)
    err = next_term * 8*66**2/min(F(1), t)
    j, jp, s, sp = (radius(v, err) for v in (j, jp, s, sp))
    y = mul(two_pi, add(mul(ell_pair, j), s))
    yp = mul(two_pi, add(add(scale(j, 1/t), mul(ell_pair, jp)), sp))
    return (j, jp), (y, yp)


DEGREE = 24
GRID = 16
FIRST = 6
LAST = 288


def coefficient_row(t, f, fp):
    zero = F(0), F(0)
    series = [f, fp]
    for n in range(DEGREE):
        # (t+z) f'' + f' + (t+z) f = 0
        numerator = add(add(scale(series[n+1], (n+1)**2),
                            scale(series[n], t)), series[n-1] if n else zero)
        series.append(scale(numerator, -1/(t*(n+1)*(n+2))))
    # F_1 = -F_0'. Both belong to the same first-order system. On the
    # disk with radius R, Gronwall bounds both by exp(3/2) B < 5 B.
    big = max(abs(x) for pair in (f, fp) for x in pair)
    R = min(t/2, F(1, 2))
    width = F(1, 2*GRID)
    ratio = width/R
    truncation = 5*big * ratio**(DEGREE+1)/(1-ratio)
    unit_round = F(1, 2**53)
    horner_rel = 2*DEGREE*unit_round/(1-2*DEGREE*unit_round)
    rows = []
    for coefficients in (series[:DEGREE+1],
                         [scale(series[n+1], -(n+1)) for n in range(DEGREE+1)]):
        c = [float((lower+upper)/2) for lower, upper in coefficients]
        a = [F.from_float(z) for z in c]
        conversion = sum(max(abs(z-l),abs(z-h))*width**n
                         for n, (z,(l,h)) in enumerate(zip(a, coefficients)))
        rounding = horner_rel * sum(abs(z)*width**n for n,z in enumerate(a))
        total = truncation + conversion + rounding + F(1, 10**280)
        rows.append((c, np.nextafter(float(total), np.inf)))
    return rows


@lru_cache(maxsize=1)
def tables():
    coeffs = np.empty((4, DEGREE+1, LAST-FIRST+1))
    errors = np.empty((4, LAST-FIRST+1))
    for i in range(FIRST,LAST+1):
        t = F(i, GRID)
        for family,(f,fp) in enumerate(initial_pairs(t)):
            for order,(c,err) in enumerate(coefficient_row(t,f,fp)):
                row = family + 2*order
                coeffs[row,:,i-FIRST] = c
                errors[row,i-FIRST] = err
    return coeffs, errors


def bessel(lo,hi):
    lo,hi = np.broadcast_arrays(np.asarray(lo,dtype=np.float64),
                                np.asarray(hi,dtype=np.float64))
    if np.any(~np.isfinite(lo) | ~np.isfinite(hi)
              | (lo < 0.4) | (hi > 18) | (hi < lo)):
        raise ValueError("Bessel argument bound must be contained in [0.4,18]")
    x = np.maximum(lo,np.minimum(hi,lo + 0.5*(hi-lo)))
    center = np.rint(x*GRID)
    delta = x-center/GRID  # exact by Sterbenz; |delta| <= 1/(2*GRID).
    idx = center.astype(np.intp)-FIRST
    coeffs, errors = tables()
    cvalues, margins = [], []
    for row in range(4):
        value = coeffs[row,DEGREE,idx]
        for n in range(DEGREE-1,-1,-1):
            value = value*delta + coeffs[row,n,idx]
        cvalues.append(value)
        margins.append(errors[row,idx])
    half_width = np.nextafter(np.maximum(x-lo,hi-x),np.inf)
    out = []
    for row in range(4):
        family = row%2
        B = np.maximum(np.abs(cvalues[family])+margins[family],
                       np.abs(cvalues[family+2])+margins[family+2])
        # For half-width <= .005 the real ODE amplification is at most
        # exp((1+1/.4)*.005)<1.018; 1.03 covers auxiliary rounding.
        # For arbitrary larger intervals Nicholson's monotonicity gives
        # |F0|<2, |F1|<4 throughout t>=.4 (the .2 bounds suffice).
        # Hence |F0'|<4 and |F1'|<=2+4/.4=12.
        slope = 1.03*B*(1 if row < 2 else 1+1/lo)
        slope = np.where(half_width <= .005, slope, 13.)
        err = np.nextafter(margins[row]+np.nextafter(slope*half_width,np.inf),np.inf)
        out.append((np.nextafter(cvalues[row]-err,-np.inf),
                    np.nextafter(cvalues[row]+err,np.inf)))
    return tuple(out)
