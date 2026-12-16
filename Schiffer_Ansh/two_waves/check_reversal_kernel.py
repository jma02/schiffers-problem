"""Test the reversal kernel identities by independent quadrature (standard library)."""
import cmath
from math import factorial, pi

nodes = [1.65*cmath.exp(2j*pi*j/96) for j in range(96)]
a = .21+.09j


def phi(z):
    return z+a/z


def psi(z):
    return z*(1+cmath.sqrt(1-4*a/z**2))/2


def b(z, v):
    return cmath.exp((.31-v*.14)/z+.2/z**2)


def coefficient(fun):
    return sum(z*fun(z) for z in nodes)/len(nodes)


def kernel(s, v, mode):
    if mode == 0:
        return coefficient(lambda y: cmath.exp(v*phi(y)-s*y)*b(y, v))
    if mode == 1:
        return coefficient(lambda y: cmath.exp(v*psi(y)-s*y))
    return coefficient(lambda y: cmath.exp((v-s)*y)*b(psi(y), v))


def compose(s, v):
    # Simpson quadrature for the integral of K_psi(s,t) K_phi(t,v).
    n = 128
    total = 0j
    for j in range(n+1):
        weight = 1 if j == 0 or j == n else 2 if j % 2 == 0 else 4
        t = v+(s-v)*j/n
        total += weight*kernel(s, t, 1)*kernel(t, v, 0)
    return (s-v)*total/(3*n)


def checks():
    assert max(abs(phi(psi(z))-z) for z in nodes) < 1e-14
    max_error = 0.
    for s, v in [(1.1, .4), (-.5+.1j, .3-.8j), (.6j, 1.1+.2j),
                 (-.8, -.3), (1+.7j, .2+.1j)]:
        expected = kernel(s, v, 0)+kernel(s, v, 1)-kernel(s, v, 2)
        assert abs(expected) > 1.e-4
        max_error = max(max_error, abs(compose(s, v)-expected))
        for y0 in (.24, .37j):
            for j in range(1, 9):
                actual = coefficient(lambda y: cmath.exp((v-s)*y)/(y+y0)**j)
                target = cmath.exp((s-v)*y0)*(v-s)**(j-1)/factorial(j-1)
                assert abs(actual-target) < 2.e-13
    assert max_error < 5.e-10
    print("Maximum kernel composition error", max_error)
    print("Shifted coefficients passed")


if __name__ == "__main__":
    checks()
