"""Checks of the geometric and energy identities in the capacity argument."""
import cmath
import math
from math import cos, sin, pi, log, acosh, sqrt


def centers(a, n):
    return [a*cos(pi*(j+0.5)/n) for j in range(n)]


def energy(a, n, minus_log_r):
    return minus_log_r/n - (n*(n-1)*log(a)+n*log(n)-(n-1)**2*log(2))/n**2


def circle(z, r, n):
    return [z+r*cmath.exp(2j*pi*j/n) for j in range(n)]


if __name__ == "__main__":
    for a in (0.13, 2.7, 9.0):
        for n in (1, 2, 3, 7, 21, 79):
            x = centers(a, n)
            minus_log_r = 12 + 3*log(n)
            absolute = sum(log(abs(u-v)) for u in x for v in x if u != v)
            assert abs((n*minus_log_r-absolute)/n**2-energy(a,n,minus_log_r)) < 2e-12
            assert abs(math.prod(sin(pi*(j+0.5)/n) for j in range(n))*2**(n-1)-1) < 1e-12
        for z in (1.25*a, -1.05*a, 0.6j*a, (1+0.1j)*a):
            sample = -sum(log(abs(z-x)) for x in centers(a,512))/512
            exact = log(2/a)-acosh((abs(z-a)+abs(z+a))/(2*a))
            assert abs(sample-exact) < 2e-13
        c1, c2 = circle(-a, 0.23*a, 64), circle(a, 0.42*a, 64)
        assert abs(sum(log(abs(u-v)) for u in c1 for v in c2)/4096-log(2*a)) < 2e-13
        for n in (10**4, 10**6, 10**8):
            for lr in (sqrt(n), n/3, n**1.2):
                e = energy(a,n,lr)
                assert abs(e-log(2/a)-lr/n) < (5+log(n))/n
        print("a =", a, "limiting capacity ratios at N=10^8",
              [math.exp(log(2/a)-energy(a,n,s)) for s in (sqrt(n),n/3,n**1.2)])
    print("capacity identities passed")
