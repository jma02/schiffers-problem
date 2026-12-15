"""Independent checks for one-wave-at-every-circular-crossing.md.

Complex arithmetic tests only the displayed geometric identities.
Simpson integration tests both edge kernels on exponential inputs.
The proof of the asymptotics is analytic, not a numerical inference.
"""
from cmath import exp
from fractions import Fraction
from math import factorial, gcd, pi


def verify_cycle(q, p, m):
    w = exp(-2j*pi*p/q)
    c = exp(-1j*pi*p*m/q) if m is not None else exp(0.123456789j)
    eta = c/c.conjugate()
    # The two complexified walls on the parameter line.
    t = 0.007 + 0.012j
    x = [(w**j*t)/(1-c*w**j*t) for j in range(q)]
    y = [(w**j*t)/(1-c.conjugate()*w**j*t) for j in range(q)]
    for j in range(q):
        for a in (0, 1):
            z = x[j]
            val = w**a*z/(1+(c-c.conjugate()*w**a)*z)
            assert abs(val-y[(j+a) % q]) < 2.e-11
    # Store leading slope and finite value for every end, in order.
    ends = []
    for j in range(0, -q, -1):
        r = w**j
        ends.append((1, 0) if j == 0 else (0, r/(c*(1-r))))
        ends.append((eta, 0) if j % q == m else
                    (0, r/(c-c.conjugate()*r)))
    delta = 0j
    for i, (a, b) in enumerate(ends):
        A, B = ends[(i+1) % len(ends)]
        delta += a*B - A*b
    b1 = w/(c-c.conjugate()*w)
    if m == 0:
        expected = -(1 + 1/w)*b1
    else:
        expected = (1 if m is None else 2)*(1/(c-c.conjugate())-b1)
    assert abs(delta - expected) < 1.e-8 * max(1, abs(expected))
    assert abs(expected) > 1.e-7


def convolution_check():
    for n in range(1, 60):
        assert sum(Fraction((-1)**j, factorial(j)*factorial(n-j))
                   for j in range(n+1)) == 0


def derivative(z, kappa):
    # Series for J'(z), including kappa.
    term = total = -kappa
    for j in range(1, 110):
        term *= -kappa*z/(j*(j+1))
        total += term
        if abs(term) < 1.e-17:
            break
    return total


def residual(s, tau):
    lam = 1.2
    kappa = lam**2
    a, b, h = exp(0.62j), 0.17-0.1j, 0.46+0.27j
    E = exp(-kappa*a*b/lam)
    # Use the predicted neighbor as a test input for the exact equation.
    def other(t):
        return -E*(1-(1+tau)*kappa*a*h*t**(-tau)/lam)
    Y = b+h*s**(-tau)
    dY = -tau*h*s**(-1-tau)
    def integrand(v):
        u = s-v
        dy = h*(s**(-tau)-u**(-tau))
        first = derivative(a*v*Y, kappa)*a*(Y+v*dY)
        second = derivative(a*s*dy, kappa)*a*(dy+s*dY)
        return exp(-lam*v)*(first+second*other(u))
    count = 8000
    step = 40/count
    value = sum((1 if i in (0, count) else 4 if i % 2 else 2)
                * integrand(step*i) for i in range(count+1))
    return abs(1+other(s)+value*step/3)


if __name__ == "__main__":
    cycles = 0
    for q in range(3, 38):
        for p in range(1, q):
            if gcd(p, q) == 1:
                for m in [None, 0, *range(2, q)]:
                    verify_cycle(q, p, m)
                    cycles += 1
    print(cycles, "cycles checked")
    convolution_check()
    for tau in [1., 0.5, 1/3]:
        vals = [residual(s, tau) for s in (100, 400, 1600)]
        print("tau", tau, "residuals", vals)
        assert all(b < a*4**(-1.6*tau) for a, b in zip(vals, vals[1:]))
