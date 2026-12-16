"""Checks for rational-exteriors-and-algebraic-arcs.md, using the standard library."""
from cmath import exp, pi
from fractions import Fraction as Q
from math import factorial, comb, sqrt


def hermite_checks():
    # Formula from the leading saddle integral versus its three-term recurrence.
    prev, cur = {}, {0: 1}
    for n in range(61):
        exact = {}
        for j in range(n//2+1):
            p = n-2*j
            exact[p] = Q((-1)**j*factorial(n), 2**j*factorial(j)*factorial(p))
            # Even Gaussian moments as products of odd numbers.
            moment = 1
            for i in range(1, 2*j, 2):
                moment *= i
            assert exact[p] == comb(n, 2*j)*(-1)**j*moment
        assert exact == cur
        assert (0 in cur) == (n % 2 == 0)
        if n % 2:
            assert cur[1] != 0
        for j, value in cur.items():
            if j:
                assert j*value == n*prev[j-1]
        nxt = {j+1: v for j, v in cur.items()}
        for j, value in prev.items():
            nxt[j] = nxt.get(j, 0)-n*value
        prev, cur = cur, nxt
    # One half-turn rotates the prospective scaled displacement by -i.
    for c in (-2, -1, 1, 2):
        assert abs(c*exp(-0.5j*pi)+1j*c) < 1e-14


def contour_checks():
    # Equation (15) against the integral of the horizontal exponential trace.
    lam, alpha = 0.8, 0.4+0.5j
    for x, y in [(0.8-0.3j, 0.9j), (1.2, -0.7), (-1j, 2+0.1j)]:
        contour = 0j
        for j in range(512):
            s = 1.5*exp(2j*pi*j/512)
            contour += exp(s*x-lam*y/s)*alpha/(s-alpha)/512
        # Integrate powers of v and (x-v) in (5) by the beta integral.
        series = sum(alpha**(m+1)*(-lam*y)**n*x**(m+n+1)
                     /(factorial(n)*factorial(m+n+1))
                     for m in range(27) for n in range(27))
        assert abs(series-contour) < 1e-11
        # Check both choices of the saddle and the sign of the incident phase.
        for sign in (1, -1):
            r = sign*2*(-lam*x*y)**0.5
            s = r/(2*x)
            assert abs(y+s*s*x/lam) < 1e-11
            assert abs(alpha*x-lam*y/alpha-r*(alpha/s+s/alpha)/2) < 1e-11


def loop_checks():
    # (11) cannot hold with a uniform constant for the model exp(R e^(-iq theta)).
    # Integrate its modulus after dividing by the initial value.
    for q in (Q(1, 2), Q(1, 3), Q(2, 5), Q(1, 7)):
        a = float(q)
        previous = 1e6
        for r in (36, 144, 576, 2304):
            n = 16384
            integral = sum(exp(r*(exp(-2j*pi*a*(j+0.5)/n).real-1)).real
                           for j in range(n))*2*pi/n
            loss = abs(1-exp(r*(exp(-2j*pi*a)-1)))
            assert loss > 0.999 and integral < 0.55*previous
            previous = integral
            assert abs(integral*a*sqrt(2*r/pi)-1) < 0.01


if __name__ == "__main__":
    hermite_checks()
    contour_checks()
    loop_checks()
    print("61 Hermite orders, both saddle signs, three contour tests and 16 loop tests passed")
