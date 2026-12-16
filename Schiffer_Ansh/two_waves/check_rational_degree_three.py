"""Exact algebraic checks for the two-pole argument. No PDE claims."""
from fractions import Fraction as F
from itertools import product


def balance():
    # Variables are t0,tinf,tr,ts,u0,uinf,ur,us (end heights).
    def differences(x):
        a, b, c, d, e, f, g, h = x
        return 2*a-h, 2*f-c, 2*b-g, 2*e-d

    for n in range(1, 5):
        assert differences((1, 1, n, n, 1, 1, n, n)) == (2-n,)*4
    for x in product(range(3), repeat=8):
        a, b, c, d, e, f, g, h = x
        s, r, v, w = differences(x)
        assert (g-h)-2*(b-a) == s-v
        assert (c-d)-2*(f-e) == w-r
        if a*b == e*f == 0:
            assert max(0, v) <= max(0, 2*b-g-h)+abs(s)
            assert max(0, w) <= max(0, 2*e-c-d)+abs(r)


def elimination():
    for r1, r2 in [(F(1, 2), F(2, 3)), (F(1, 4), -F(1, 4)),
                   (-F(2, 5), F(3, 4))]:
        s1, s2 = 1/r1, 1/r2
        R0, R1, S0, S1 = r1*r2, r1+r2, s1*s2, s1+s2

        def R(t):
            return (t-r1)*(t-r2)

        def S(t):
            return (t-s1)*(t-s2)

        for z, u in product(map(F, range(6, 14)), repeat=2):
            p, q = S(u)/R(u)/z**2, S(z)/R(z)/u**2
            v = S(z)/(q*R(z))
            k = (1-p*z**2)*v+S0-p*z**2*R0
            ell = -S1+p*z**2*R1
            assert v == u*u and k+ell*u == 0
            assert ((1-p*z*z)*S(z)+q*(S0-p*z*z*R0)*R(z))**2 == (
                q*R(z)*ell**2*S(z))
        if R1 == 0:
            assert S1 == 0
            for p, q in product([F(3), F(7, 5), -1/R0], repeat=2):
                top, mid, low = -p*(1+q*R0), 1-p*S0+q*S0-p*q*R0**2, S0*(1+q*R0)
                if q == -1/R0:
                    assert mid == (1-S0/R0)*(1+p*R0)
                assert (top == mid == low == 0) == (p == q == -1/R0)
                for z in map(F, range(1, 10)):
                    assert top*z**4+mid*z**2+low == (
                        (1-p*z*z)*S(z)+q*(S0-p*z*z*R0)*R(z))


if __name__ == "__main__":
    balance()
    elimination()
    print("PASS: four height balances, signed differences, elimination, opposite poles")
