"""Checks for passing-the-critical-circle-between-clusters.md.

Uses only the standard library and the existing two-row algebra checks.
"""
from fractions import Fraction as F
from math import sqrt
from check_two_bounded_rows import check_coefficients, check_shift


def path_test():
    # Work at h=1. The tent's entire base sees only one forbidden disk.
    d = F(1, 100)
    half_width = F(1, 16)
    height = F(1, 32)
    assert half_width**2 + d**2 < F(1, 8)**2
    assert (2*half_width)**2 + (2*d)**2 < 1
    assert half_width**2 + (height+d)**2 < F(1, 8)**2
    assert height*(1-d/half_width) > d
    assert height/half_width == F(1, 2)
    # Test all edges of the resulting path, including near the endpoints.
    def dot(a, b):
        return (a*b.conjugate()).real

    def distance(q, a, b):
        t = dot(q-a, b-a) / dot(b-a, b-a)
        return abs(q-(a+min(1., max(0., t))*(b-a)))

    count = 0
    for off in range(-12, 13):
        for offset in (-.03, 0., .013):
            centers = [(1.003*i + .13 + offset)
                       + 1j*((-1)**i*off/1000) for i in range(7)]
            centers += [z+1.005j for z in centers]
            for y in [-.003, 0., .003]:
                if min(abs(z-y*1j) for z in centers) < 1/8:
                    continue
                path = [1j*y]
                for c in centers:
                    if abs(y-c.imag) < .01:
                        direction = 1 if y >= c.imag else -1
                        mid = complex(c.real, y)
                        path.extend([mid-1/16, mid+direction*1j/32, mid+1/16])
                path.append(complex(7, y))
                for a, b in zip(path, path[1:]):
                    assert b.real > a.real
                    assert abs((b-a).imag) <= .51*(b-a).real
                    assert min(distance(z, a, b) for z in centers) >= .01-1e-12
                count += 1
    print(count, "paths checked segment by segment")


def bounds():
    # Re(I') - f' Im(I') in the graph parameter, after division by lambda^2.
    assert 1-sqrt(2)/8-(1+sqrt(2)/8)/4 > .5
    # Compare inverse-distance costs with the integral of the monotone
    # profile, on [h,2h] and [2r,4r] for each ring r to 2r.
    assert 2*F(1000, 9) < 223
    assert F(1, 2)-F(1, 4) == F(1, 4)
    for n in range(2, 18):
        h = F(1, 2**n)
        for power in (1, 2):
            for profile in ([h**power] + [(2**i*h)**power
                                          for i in range(1, n+1)],
                            [F(i >= n//2) for i in range(n+1)]):
                estimate = F(1000, 9)*profile[0]/h
                estimate += sum(profile[j]/(2**(j-1)*h)
                                for j in range(1, n+1))
                integral = sum(profile[j]/(2**(j+1)*h)
                               for j in range(n+1))
                assert estimate <= 223*integral
    print("Outward derivative margin and dyadic cost checked")


if __name__ == "__main__":
    path_test()
    bounds()
    check_coefficients()
    check_shift()
