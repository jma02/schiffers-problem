"""Exact, finite algebra checks for one-disk-and-rough-components.md.

These check the algebra only. They are not numerical evidence for
unique continuation, boundary regularity, or infinite series estimates.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def shift_exponential(v, a):
    return [sum(a**j * v[i+j] / factorial(j)
                for j in range(len(v)-i)) for i in range(len(v))]


def check_conjugation():
    # A zero high-end slot keeps the finite truncation from altering M.
    for a in (Q(1, 9), Q(1), Q(13, 4), Q(7)):
        p = a*a
        for k in range(16):
            q = [Q(i == k) for i in range(17)]
            v = shift_exponential(q, -a)
            mv = [-i*x + a*((v[i-1] if i else 0)
                               + (v[i+1] if i+1 < len(v) else 0))
                  for i, x in enumerate(v)]
            actual = shift_exponential(mv, a)
            # Independent calculation in ordinary powers of u from
            # -u Y_u - p integral_1^u Y, then renormalize.
            y = [(-a)**i * x / factorial(i) for i, x in enumerate(q)]
            dy = [p*sum(x/(i+1) for i, x in enumerate(y))]
            dy += [-i*y[i] - p*y[i-1]/i for i in range(1, len(y))]
            target = [x*factorial(i)/(-a)**i for i, x in enumerate(dy)]
            assert actual == target
    print("64 basis tests of (4)-(5) passed, including the alternating signs")


def check_endpoint():
    # Retain the coefficient of p A_1 h' modulo q'. The two derivatives
    # of the zero graphs have relative sign +1 or -1.
    for q, h, t in product((Q(2), Q(-4, 3), Q(5, 7)), repeat=3):
        m, dm = 1/q, -1/q**2
        iv = -(1-h)
        iy_direct = -(1-t)
        assert iv - iy_direct == h-t
        iy_reflected = 1-t
        endpoints = (m-1) - (q-1)*dm
        assert -iv - dm*iy_reflected + endpoints == m-h+dm*(t-q)
    print("Direct and reciprocal endpoint signs in (23) passed")


def check_kernel():
    for p in (Q(1, 25), Q(49, 4)):
        c = [(-p)**j/factorial(j)**2 for j in range(24)]
        for j in range(len(c)-1):
            assert (j+1)**2*c[j+1] == -p*c[j]
        assert c[0] == 1 and c[1] == -p
        for u, v in product((Q(0), Q(2, 3), Q(-7, 4)), repeat=2):
            value = sum(x*(u*v)**j for j, x in enumerate(c))
            # (3) for both traces equal to one, term by term.
            du = sum(c[j]*v**j*u**j for j in range(1, len(c)))
            dv = sum(c[j]*u**j*v**j for j in range(1, len(c)))
            assert 2-value+du+dv == value
    print("Kernel recurrence, endpoint coefficients and constant-trace test passed")


def check_words():
    # Evaluate formal Laurent polynomials in the rotation T at 2.
    # Unitarity is irrelevant for these identities.
    rotation, period = Q(2), Q(11, 3)
    count = 0
    for word in product((1, -1, 2, -2, 3, -3), repeat=6):
        n, state, weighted, primitive = 0, Q(0), Q(0), Q(0)
        for letter in word:
            if abs(letter) == 1:
                step = letter
                state *= rotation**step
                primitive += step*rotation**(-min(n, n+step))*period
                n += step
            else:
                contribution = Q(letter, 5)
                state += contribution
                weighted += rotation**(-n)*contribution
                primitive += rotation**(-n)*contribution
        assert rotation**(-n)*state == weighted
        net = period*(1-rotation**(-n))/(1-1/rotation)
        assert primitive == weighted+net
        count += 1
    print(count, "words passed the order and cancellation tests in (6)-(8)")


if __name__ == "__main__":
    check_conjugation()
    check_endpoint()
    check_kernel()
    check_words()
