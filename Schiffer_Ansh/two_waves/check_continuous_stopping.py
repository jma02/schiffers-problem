"""Finite checks for no-continuous-stopping-interval.md."""
import math


def ratios():
    # Independent differentiation by the quotient rule, retaining both
    # kernel terms in m' and b'. No numerical differentiation.
    for z in (0.5j, 0.3+0.9j, -2+1j):
        for p in (0.1, 0.5, 2.0):
            origin = 1.1-0.4j
            m, n = 1-2j, -3+0.3j
            a, b = 0.5+0.8j, 2+0.3j
            r, h = 1j, -1+2j
            t = p*(origin-z)
            dm, dn = a+t*m, b+t*n
            da, db = r-0.5*t*t*m, h-0.5*t*t*n
            q = n/m
            dq = (dn-q*dm)/m
            g = (b-q*a)/m
            assert abs(dq-g) < 2e-14
            dg = (db-dq*a-q*da-g*dm)/m
            v = 1j*g/m
            dv = 1j*(dg-v*dm/1j)/m
            left = v*dv/dq
            right = -(h-q*r-3*g*a)/m**3+2*t*g/m**2
            assert abs(left-right) < 1e-13
            recovered = origin-m*m/(2*p*g)*(left+(h-q*r-3*g*a)/m**3)
            assert abs(recovered-z) < 1e-12
            assert abs((1/g)*dq-1) < 1e-14
    print("ratio, derivative, recovery and inverse speed checked")


def partition():
    for fn in (math.sqrt, lambda x: x, lambda x: x**4):
        previous = math.inf
        for n in (4, 16, 64, 256, 1024):
            jumps = [fn((j+1)/n)-fn(j/n) for j in range(n)]
            value = sum(d**1.5 for d in jumps)
            assert value <= math.sqrt(max(jumps))+1e-13
            assert value < previous
            previous = value
    print("partition estimate checked")


if __name__ == "__main__":
    ratios()
    partition()
