"""Rational upper bounds on the modal sums in soft-enclosure-modes.md."""

from fractions import Fraction as F
from math import factorial


def sin_cos(x):
    # Lagrange remainder, since the absolute value of every derivative is <=1.
    sine = sum((-1)**j * x**(2*j+1) / factorial(2*j+1) for j in range(20))
    cosine = sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(20))
    error = x**40 / factorial(40)
    return (sine-error, sine+error), (cosine-error, cosine+error)


def regular(l, x):
    t = x**l
    for j in range(1, 2*l+2, 2):
        t /= j
    total = t
    for m in range(16):
        t *= -x**2 / (2*(m+1)*(2*l+2*m+3))
        total += t
    first_omitted = -t*x**2 / (2*17*(2*l+35))
    return total+first_omitted, total


def hankel_square(l, r):
    c = F(1)
    total = c
    for m in range(l):
        c *= F((2*m+1)*(l*(l+1)-m*(m+1)), 2*(m+1)) / r**2
        total += c
    return total/r**2


def certificate(a, r, eta, threshold):
    sine, cosine = sin_cos(a)
    m0 = (cosine[0]/a, cosine[1]/a)
    m1 = (cosine[0]/a**2+sine[0]/a, cosine[1]/a**2+sine[1]/a)
    irregular = [m0, m1]
    for l in range(1, 10):
        u, v = irregular[-2:]
        irregular.append(((2*l+1)*v[0]/a-u[1], (2*l+1)*v[1]/a-u[0]))
    assert m0[1] < 0 < m1[0] and irregular[2][0] > 2*m1[1]/a
    first, second = F(0), F(0)
    for l in range(10):
        jl, ju = regular(l, a)
        ml = irregular[l][0]
        assert jl > 0
        lower_q = ml/(ju if ml >= 0 else jl)
        assert lower_q+eta > 0
        weight = (2*l+1)/(lower_q+eta)
        first += weight
        second += weight*hankel_square(l, r)
    # The numerator term for l=10 bounds the respective omitted tails
    # by two first terms, or by 5/2 first terms, as proved in the note.
    tail_start = 21*regular(10, a)[1]/irregular[10][0]
    first += 2*tail_start
    second += F(5, 2)*tail_start*hankel_square(10, r)
    bound_squared = (1+eta**2)*first*second
    assert bound_squared < threshold**2
    sr, cr = sin_cos(r)
    if r < 5:
        assert sr[0]-r*cr[1] > 0  # r^2 j_1(r)
    else:
        assert (3-r**2)*sr[1]-3*r*cr[1] > 0  # r^3 j_2(r)
    return float(bound_squared)


if __name__ == "__main__":
    for a, r, eta, threshold in ((F(33,20), F(89,20), F(9,8), F("0.996")),
                                 (F(15,8), F(57,10), F(7,5), F("0.998"))):
        value = certificate(a, r, eta, threshold)
        print(f"ka={a}, kR={r}, squared amplitude bound {value:.9f} < {threshold}^2")
