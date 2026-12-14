"""Checks for component-count-on-a-complete-ring.md. Requires python-flint."""
from fractions import Fraction as F
import cmath
import math
from check_complete_ring import root, slope, Z, lam, b, arb


def weights():
    ratio = F(3, 4)
    for u in (F(1), F(6, 5), F(3)):
        for J in (2, 9, 20):
            inner = {k: u**min(J, abs(k)) for k in range(-64, 65)}
            outer = {k: inner[k]*ratio**(-abs(k)) for k in inner}
            for k in inner:
                assert outer[k]*ratio**abs(k) == inner[k]
            for w in (inner, outer):
                for m in range(-32, 33):
                    for n in range(-32, 33):
                        assert w[m+n] <= w[m]*w[n]
    print("Capped weights and transfer identity passed.")


def matrix():
    # At the singular leading triple 1,-1,20 replace 20 by -20.
    def row(m):
        j = abs(m)
        return (slope(j, b), -slope(j, b*lam)*lam**m,
                Z(j, root)*(b/root)**m)
    x, y, z = map(row, (1, -1, -20))
    det = sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-y[(i+2)%3]*z[(i+1)%3])
              for i in range(3))
    assert abs(det) > arb("0.01")
    print("Nonzero complementary minor", det)


def concentration():
    for n in (1, 11, 31, 101):
        angles = [2*math.pi*i/n + 0.012*math.sin(i) for i in range(n)]
        for J in (7, 23, 73):
            moments = [sum(cmath.exp(-1j*m*x) for x in angles)/n
                       for m in range(1, J+1)]
            upper = 1+2*sum(map(abs, moments))
            for a in angles[:5]:
                mass = sum(abs(math.remainder(x-a, 2*math.pi)) <= 1/J
                           for x in angles)/n
                conv = 1+2*sum((1-m/(J+1))*(mu*cmath.exp(1j*m*a)).real
                                for m, mu in enumerate(moments, 1))
                assert (J+1)*math.cos(1)**2*mass <= conv+1e-11
                assert conv <= upper+1e-11
    print("Fejer kernel and projected mass bounds passed.")


if __name__ == "__main__":
    weights()
    matrix()
    concentration()
