"""Exact rational checks for the two filled-set Hausdorff radii."""

from fractions import Fraction as Q
from math import isqrt


def sqrt_up(a):
    """Upper rational square root, with absolute error at most 10**-110."""
    a = Q(a)
    scale = 10**110
    return Q(isqrt(a.numerator * scale**2 // a.denominator) + 1, scale)


def main():
    delta = Q(1, 10**42)
    sd = Q(1, 10**21)
    delta_point = Q(1, 10**120)
    sp = Q(1, 10**60)
    h, eta = Q(1, 10**26), Q(1, 10**5)
    b = Q(101, 100)
    pi_max = Q(22,7)
    k = Q(129,20) + Q(1,10**6)
    k_min = Q(129,20) - Q(1,10**6)
    assert sd*sd == delta and sp*sp == delta_point and k*k < 42
    assert 4*sqrt_up(3) < 7 and 8*sqrt_up(1/(1-delta)) < 9
    p = 7*delta+9*sd*sqrt_up((b*b-1)/2)+(b-1)*sqrt_up(b/2)
    assert p < Q(8,1000) and 1-42*p*p > Q(997,1000)
    assert 800*sqrt_up(2*pi_max) < 2010
    assert (2010*9+8800+42*p*5800*delta)/Q(997,1000) < 27000
    assert 27000+8800 < 36000 and p*27000+5800*delta < 220
    assert 810*sqrt_up(pi_max*(b*b-1))+36000*sd < 220
    assert (2-2*delta)/4 > Q(49,100)
    assert Q(49,100)*16/(1+4*sd) > 1
    assert 4*sd+(1+4*sd)*delta <= 5*sd

    # Pointwise route at 10^-120. The two normalized map bounds on
    # the reporting circle follow with exp(x)<=1+2x for 0<=x<=1/2.
    r0 = 1+4*sp
    s = 1+h
    assert s-r0 > h/2 and s/r0 > 1+h/2 and s*(1+delta_point) < 1+2*h
    H = 4*sp+5*sp*(s+r0)/(s-r0)
    Hp = 10*r0*sp/(s-r0)**2
    assert H < 30*sp/h and Hp < 80*sp/h**2
    DF = 2*H+s*(1+2*H)*Hp
    assert DF < 200*sp/h**2
    argument_shift = h+2*s*H
    assert argument_shift < h+100*sp/h
    mean_bound = 4*36000/(Q(99,100)*sqrt_up(3))
    # sqrt(pi)>sqrt(3)>1.7, so the latter coarse rational is sufficient.
    assert mean_bound < 200000 and 4*36000 < 200000*Q(99,100)*Q(17,10)
    top_error = (s*810*DF+s*39000*argument_shift
                 +s*(1+DF)*200000*sp/h+810*h)
    assert top_error < Q(3,1000)
    point_error = (Q(3,1000)*eta+220*sqrt_up(2*h/eta)
                   +84*(220*sp+1600*h*sqrt_up(13*h)))
    assert point_error < Q(5,100)*eta

    # Artificial-contour route at 10^-42.
    s0, sigma = 4*sd, 5*sd
    area = pi_max*((1+eta)**2-1)
    image_area = pi_max*(((1+eta)*(1+sigma))**2-1)
    assert sqrt_up(area) < Q(9,1000) and sqrt_up(image_area) < Q(9,1000)
    assert area*sigma+3*pi_max < 10
    assert sqrt_up(area*((1+eta)**2*sigma+6)) < Q(23,1000)
    assert 2*sqrt_up(10*area)+10*sqrt_up(sigma) < Q(6,100)
    assert sqrt_up(10) < Q(317,100)
    assert Q(6,5)*36000+42*220*Q(9,1000) < 44000
    coeff = (Q(6,5)*(810*Q(317,100)+39000*Q(23,1000))
             +42*(69*Q(6,100)+2100*Q(9,1000)*Q(23,1000)))
    assert coeff < 4500
    outer = 44000*sd+4500*sqrt_up(sigma)
    gradient = (36000*sd+810*sqrt_up(7*sigma))*sqrt_up(2*s0/eta)
    mass = 84*(220*sd+800*sigma*sqrt_up(7*sigma))
    assert outer+gradient+mass < Q(33,10**8) < Q(5,100)*eta
    assert k_min*(Q(6,5)-Q(1008,1000)) > 1
    assert 2*pi_max*b*(1+k*k)/16*(36000**2+220**2)/Q(5,1000) < 2200000**2
    assert 2200000*sd+Q(1100,10**6) < Q(2,1000)
    assert (Q(2,100)+49*delta**2)*k*k < 1
    print(f"Outer + inner pairing error < {float(outer+gradient+mass):.6g}")
    print("Both radii and the frequency-band exterior margins verified.")


if __name__ == "__main__":
    main()
