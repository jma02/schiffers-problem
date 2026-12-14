"""Exact checks for cassini-ovals-two-prescribed-waves.md.

The walk labels track the constant exponent in units B and the
inverse-square coefficient in units B q. No asymptotic inference is
made from these finite checks.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def state(n):
    if n % 2 == 0:
        return "large", (-1 if (n//2) % 2 else 1)
    return "bounded", (-1 if ((n-1)//2) % 2 else 1)


def transport(sequence, base=17, c=3):
    # The multiplier for a large side of sign eta is
    # exp(B eta (xi c - base)) (1 + B q eta xi/T^2).
    # The bounded side multiplier is 1 - 2 B q eta xi/T^2.
    n, const, coeff = 0, base, 0
    for change in sequence:
        kind, sign = state(n)
        next_kind, next_sign = state(n+change)
        assert kind != next_kind
        if kind == "large":
            eta, xi = sign, next_sign
            const += eta*(xi*c-base)
            coeff += eta*xi - (-2*eta*xi)
        else:
            eta, xi = next_sign, sign
            const -= eta*(xi*c-base)
            coeff += -2*eta*xi - eta*xi
        n += change
    kind, sign = state(n)
    assert const == n*c+(sign*base if kind == "large" else 0)
    assert coeff == 3*n
    return const, coeff


def check_walks():
    words = 0
    for length in range(14):
        for walk in product((-1, 1), repeat=length):
            forward = sum(walk)
            reduced = (1,)*forward if forward >= 0 else (-1,)*(-forward)
            assert transport(walk) == transport(reduced)
            words += 1
    pairs = 0
    for n, m in product(range(-39, 40, 2), range(-40, 41, 2)):
        xn, dn = transport(((1 if n > 0 else -1),)*abs(n))
        xm, dm = transport(((1 if m > 0 else -1),)*abs(m))
        xi, eta = state(n)[1], state(m)[1]
        diff = (dn-2*eta*xi)-(dm+eta*xi)
        assert diff == 3*(n-m-eta*xi)
        assert (diff == 0) == (abs(n-m) == 1)
        if not diff:
            assert xn == xm+eta*(xi*3-17)
        pairs += 1
    print(words, "signed walks and", pairs, "terminal pairs passed")


def check_coefficients():
    for c, a, p, eta, xi in product(
        (Q(1, 8), Q(1, 2), Q(9, 10)), (Q(2), Q(5, 2)),
        (Q(4, 7), Q(5)), (-1, 1), (-1, 1)
    ):
        q = 1/(2*c)
        assert 2*c*q == 1
        b = -p/a
        # Bounded side from (-p eta T) times (-2 xi q/T^3).
        assert (-p*eta)*(-2*xi*q)/a == -2*b*eta*xi*q
        # Large side. Compare the integrated kernel power by power
        # with the exponential and its first derivative in the offset.
        h = xi*c-17
        for j in range(1, 9):
            c_j = (-p*eta)**j/(factorial(j)*factorial(j-1))
            moment = factorial(j-1)/a**j
            assert c_j*h**j*moment == (b*eta*h)**j/factorial(j)
            assert c_j*j*h**(j-1)*xi*q*moment == (
                b*eta*xi*q*(b*eta*h)**(j-1)/factorial(j-1))
    print("Square root, integration and multiplier signs passed")


if __name__ == "__main__":
    check_coefficients()
    check_walks()
