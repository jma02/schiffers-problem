"""Rational checks for three-dimensional-volume-from-two-waves.md."""
from fractions import Fraction as F
from math import comb, factorial


def atan_bounds(x, terms):
    # Alternating series with even number of terms gives the lower bound.
    assert 0 < x < 1 and terms % 2 == 0
    lo = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(terms))
    return lo, lo+x**(2*terms+1)/(2*terms+1)


a, b = atan_bounds(F(1, 5), 20)
c, d = atan_bounds(F(1, 239), 6)
lo, hi = F(3141592653589, 10**12), F(3141592653590, 10**12)
assert lo < 16*a-4*d < 16*b-4*c < hi  # Machin's identity


def peak(q, v, root_lower):
    # S = pi + q - atan(q), using atan(4/5)=pi/4-atan(1/9).
    assert q in (1, F(4, 5))
    S = 3*lo/4 + q + (atan_bounds(F(1, 9), 10)[0] if q != 1 else 0)
    assert root_lower**3 < v and S**2/v > hi**2/root_lower
    return 3*S*(S**2/v-hi**2/root_lower)/(2*hi**2*q**3)


def kernel(degree, lower):
    # Coefficients in ascending powers. The sign of each entire paired
    # term is known for 0 <= r <= 1.1.
    assert (degree % 2 == 1) == lower
    poly = [F(0)]*(2*degree+2)
    for j in range(degree+1):
        pi = lo if lower == (j % 2 == 0) else hi
        a = (-1)**j*pi**(2*j)/factorial(2*j+1)
        poly[2*j] = a
        poly[2*j+1] = -a*j/(2*j+2)
    return poly


def bernstein_lower(poly, pieces=16):
    n = len(poly)-1
    step = F(11, 10*pieces)
    bound = []
    for j in range(pieces):
        # Expand in t = (r - j*step)/step on [0,1].
        coeffs = [step**k * sum(poly[l] * comb(l,k) * (j*step)**(l-k)
                     for l in range(k,n+1)) for k in range(n+1)]
        for i in range(n+1):
            bound.append(sum(coeffs[k]*comb(i,k)/comb(n,k) for k in range(i+1)))
    assert min(bound) > 0
    return min(bound)


if __name__ == "__main__":
    single = peak(F(1), F(207,200), F(10115,10000))
    average = peak(F(4,5), F(407,400), F(100579,100000))
    assert single > F(574,1000)
    assert average > F(655,1000)
    print("Peak square bounds:", float(single), float(average))

    assert (hi*F(11,10))**2 < 20
    p = kernel(5, True)
    p[0] -= F(972,1000)
    p[2] += F(6,5)
    q = kernel(6, False)
    assert q[0] == 1 and q[1] == 0
    q = [-a for a in q[2:]]
    q[0] -= F(71,100)
    print("Kernel margins:", float(bernstein_lower(p)), float(bernstein_lower(q)))
    assert 1 - F(71,100)*F(11,10)**2 < 2*F(574,1000)-1
    t = F(71,120)
    assert t*F(6,5) == F(71,100)
    bound = (1-t*F(972,1000))/(1-t*t)
    assert bound < F(654,1000)
    print("Mean peak square upper bound:", float(bound))
