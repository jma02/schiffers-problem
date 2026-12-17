"""Checks for thin regions. Run with assertions enabled."""
from fractions import Fraction as F
from math import acos, sqrt, tan, pi


def bessel_sign(x):
    # Power series for J_0. Beyond the first term magnitudes decrease.
    term = total = F(1)
    for i in range(1, 10):
        term *= -x*x/(4*i*i)
        total += term
    return total, total-term


def angle_lower(r, lo, root_hi):
    # Alternating cosine lower polynomial through degree ten.
    t = F(1)
    c = F(1)
    for i in range(1, 6):
        t *= -lo**2/((2*i-1)*2*i)
        c += t
    assert 0 < lo < F(3, 2)
    assert c > 0 and c*c > r
    assert root_hi**2 > r*(1-r)
    return lo-root_hi


def examples():
    jl, jh = F('2.404'), F('2.405')
    assert bessel_sign(jl)[0] > 0 and bessel_sign(jh)[1] < 0
    # J_0'=-J_1<0 up to jh, by the first two terms of 2*J_1(x)/x.
    assert 1-jh**2/8 > 0
    scale = F('1.1')
    d = F('0.417')
    assert d*d > 1-1/scale**2
    b = angle_lower((scale**2-1)/2, F('1.24'), F('.307'))
    planar = 14*scale*b/(d*jh**2)
    b = angle_lower(scale**2-1, F('1.094'), F('.408'))
    # pi < 22/7.
    spatial = F(15, 2)*scale**2*jl**2*b/(F(22, 7)**3*d)
    assert planar > F('5.9') and spatial > F('2.7')
    print("Rational lower bounds on planar and spatial factors:", planar, spatial)


def sampling():
    # Scale sqrt(delta)=1. Test the exact optimal spacing in (2).
    for n in range(1, 100):
        r = n/100
        L = 2*acos(sqrt(r))
        opt = 2*(acos(sqrt(r))-sqrt(r*(1-r)))
        assert abs(L-2*r*tan(L/2)-opt) < 1e-13
        for j in range(1, 200):
            x = pi*j/200
            assert x-2*r*tan(x/2) <= opt+1e-13
            # Product example has ratio 1 to the leading term.
            assert 0 < opt/pi < 1
    print("Optimal spacings: 99, comparison spacings per case: 199")


def singular_form():
    # G = vv^T + diag(q/c,0), v=(z,1).  Q=diag(q,0).
    # (G^-1)_11 attains the claimed compressed bound c/q.
    for z in range(-8, 9):
        for c in (F(1, 2), F(3), F(11)):
            q = F(17, 3)
            a, b, d = z*z+q/c, z, 1
            det = a*d-b*b
            assert det > 0 and d/det == c/q
            # Vary the offset distribution of the vertical samples.
            weights = [q*F(m, 6) for m in range(4)]
            assert sum(weights) == q
            assert sum(w*d/det for w in weights) == c
    print("Singular form compression: 51 exact rational tests")


if __name__ == "__main__":
    examples()
    sampling()
    singular_form()
