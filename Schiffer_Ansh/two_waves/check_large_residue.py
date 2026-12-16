"""Finite checks for large-residue-at-zero.md. Standard library only."""
import cmath
from math import pi, sqrt, exp, factorial


def p(h):
    return 1-(h+1/h)/2


def separation():
    N = 0
    for h_abs, j_abs in [(1., .7), (.76, 1.), (.4, .4), (.72, .3), (.15, .62)]:
        for theta in [0., .1, pi/2, .74, 2.]:
            for offset in [0., pi, .51, pi/2, -theta]:
                for shift in [.2, .51, pi/2, 2.4]:
                    h = h_abs*cmath.exp(1j*theta)
                    j = j_abs*cmath.exp(1j*(theta+offset))
                    if abs(h-j) < 1e-7:
                        continue
                    pairs = []
                    for angle in (0, pi, shift, shift+pi):
                        u = cmath.exp(1j*angle)
                        if min(abs(h*u-1), abs(j*u-1)) > 1.e-7:
                            pairs.append((p(h*u), p(j*u)))
                    assert len(pairs) >= 3
                    assert all(abs(a-b) > 1.e-8 for a, b in pairs)
                    z = min((a for pair in pairs for a in pair), key=abs)
                    assert abs(z) > 1.e-8
                    assert abs(z.imag) > 1.e-8 or z.real < 2-1.e-8
                    assert any(min(abs(z-a), abs(z-b)) > 1.e-8 for a, b in pairs)
                    N += 1
    print(N, "noncoincident configurations passed")


def collision():
    for h in [.3+.2j, .7j, -.32+.7j]:
        alpha = 1.1j
        s = alpha/h
        gamma = s/h
        sigma = -1/gamma
        assert abs(p(alpha/s)-p(gamma/s)) < 1.e-12
        # The inverse angular coordinate branches have opposite
        # log derivatives. The spectral differential changes sign
        # a second time when going from v to q = -1/v.
        assert abs((h-1/h)+(gamma/s-s/gamma)) < 1.e-12
        v = -1/gamma
        dv = 1/gamma**2
        assert abs(-sigma/(dv*gamma)-1) < 1.e-12
        assert abs(v-sigma) < 1.e-12
        for y in [.001+.02j, -.01j]:
            assert abs(p(gamma/(s*cmath.exp(y)))-p(h*cmath.exp(y))) < 1.e-12
    print("Two inverse branches and differential residues passed")


def integration():
    # Leading square-root kernel with a vanishing initial series:
    # integral e^(-2Tp) [1/T - 4p] dp/sqrt(p) = 2 sqrt(P) exp(-2TP)/T.
    for P in [.25, .75, 1.2]:
        for T in [.5, 1., 3.]:
            n = 3000
            samples = [exp(-2*T*P*(j/n)**2)*(1/T-4*P*(j/n)**2)
                       for j in range(n+1)]
            result = 2*sqrt(P)/(3*n)*sum(
                z*(1 if j in [0,n] else 4 if j%2 else 2)
                for j,z in enumerate(samples))
            assert abs(result-2*sqrt(P)*exp(-2*T*P)/T) < 1.e-12
    for l in range(1, 10):
        value = 1
        for j in range(l):
            value /= j+.5
        assert abs(value-4**l*factorial(l)/factorial(2*l)) < 1.e-12
    print("Endpoint terms and repeated primitives passed")


def sheets():
    for n in range(-5, 8):
        L = .4+1j*pi
        x = .83+1.9j
        z1, v1 = None, None
        for l in [n, n+1]:
            H = 8+1j*pi*l
            z, v = H-x, H+x-L
            T = (-1)**l*cmath.exp(H)
            s = (-1)**l*cmath.exp(x)
            assert abs(s*cmath.exp(z)/T-1) < 1.e-12
            assert abs(cmath.exp(L+v)/(s*T)-1) < 1.e-12
            if z1 is not None:
                assert abs(z-z1-1j*pi)+abs(v-v1-1j*pi) < 1.e-12
            z1, v1 = z, v
    print("Consecutive square-root determinations passed")


if __name__ == "__main__":
    separation()
    collision()
    integration()
    sheets()
