"""Interval bounds on extinction and first far-field derivatives for every K inside kR=2."""

import math
from fractions import Fraction

from hard_shell_annulus_certificate import Box
from soft_gaussian_triple_check import ORDER, regular_series


def certificate():
    x = Box(2)
    sine_term, cosine_term = x, Box(1)
    sine, cosine = sine_term, cosine_term
    for j in range(1, 23):
        sine_term = -sine_term*x.square()/((2*j)*(2*j+1))
        cosine_term = -cosine_term*x.square()/((2*j-1)*(2*j))
        sine, cosine = sine+sine_term, cosine+cosine_term
    sine, cosine = sine.widen(1e-39), cosine.widen(1e-39)
    regular = regular_series(x, False, 42)
    irregular = [-cosine/x, -cosine/x.square()-sine/x]
    for l in range(1, ORDER):
        irregular.append((2*l+1)*irregular[l]/x-irregular[l-1])
    assert irregular[-1].hi < irregular[-2].lo < -1
    # tan(alpha/2)=7/20, so sin(alpha) and cos(alpha) are rational.
    s, c = Box(280)/449, Box(351)/449
    moment, derivative = Box(0), Box(0)
    for l, (j, y) in enumerate(zip(regular, irregular)):
        denominator = j*c-y*s
        assert denominator.lo > 0 and j.lo > 0
        term = (2*l+1)*j/denominator
        moment, derivative = moment+term, derivative+term*(l*(l+1)/2)
    first = ORDER+1
    lead = Fraction((1+first*(first+1)//2)*2**first*449,
                    math.prod(range(1,2*first,2))*280)
    # Successive weighted tail ratios after first are at most 4/(2*first+1).
    assert lead/(1-Fraction(4, 2*first+1)) < Fraction(1, 10**15)
    moment, derivative = moment.widen(1e-15), derivative.widen(1e-15)
    extinction = (1+c)*moment/2
    slope_sq = moment*derivative
    assert extinction.hi < 5.751 and moment.hi < 6.456
    assert slope_sq.hi < (8.158**2)
    print("k Im F(d,d) < 5.751; k |F| < 6.456; k |angular modulus slope| < 8.158")
    return extinction, moment, slope_sq


if __name__ == "__main__":
    certificate()
