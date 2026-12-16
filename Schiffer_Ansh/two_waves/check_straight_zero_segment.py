"""Finite checks for straight-zero-segment-at-limiting-pairs.md."""
from fractions import Fraction
from math import factorial


def coefficient():
    for a in range(1, 14):
        for b in range(a+1, 22):
            for d in range(10):
                D = Fraction(b, a+d+1)-Fraction(a, b+d+1)
                assert D == Fraction((b-a)*(b+a+d+1), (a+d+1)*(b+d+1))
                assert D > 0
    print("all tested minor coefficients are strictly positive")


def variation():
    # V(x,y) with V(0,y)=y^m and V(x,0)=0
    p = 0.8
    for m in range(1, 9):
        for x in (0.4-0.2j, 0.8+0.7j):
            for y in (-0.6+0.2j, 0.3j):
                terms = [(-p*x)**j*y**(m+j)*factorial(m) /
                         (factorial(j)*factorial(m+j)) for j in range(22)]
                dx = sum(j*s/x for j, s in enumerate(terms))
                integral = sum(s*y/(m+j+1) for j, s in enumerate(terms))
                assert abs(dx+p*integral) < 1e-13
    print("first-coordinate variation checked")


def normal_shift():
    # Re(w^m)-t=0 close to the branch angle pi/(2m). The derivative
    # in the angular parameter is -m*r^m, so the shift is -t/(m*r^m).
    import math
    for m in range(1, 10):
        for radius in (0.65, 0.93, 1.1):
            t = 1e-6*radius**m
            change = math.acos(t/radius**m)/m-math.pi/(2*m)
            assert abs(m*change+1e-6) < 1e-14
    print("normal displacement on a regular part of a multiple branch checked")


if __name__ == "__main__":
    coefficient()
    variation()
    normal_shift()
