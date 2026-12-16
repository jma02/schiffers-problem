"""Finite checks for finite-reflection-lines-at-limiting-pairs.md."""
import cmath


def reflect(z, c, v):
    return c+v*v*(z-c).conjugate()


def products():
    c, b = 0.8+1.7j, -3.4+4.3j
    for theta in (0, 0.123, 0.89):
        for phi in (theta, -theta, 2.1):
            u, v = cmath.exp(1j*theta), cmath.exp(1j*phi)
            s = reflect(reflect(0, c, u), b, v)
            rot = (v*u.conjugate())**2
            for z in (0.45j, 1+2j, -3.24):
                assert abs(reflect(reflect(z, c, u), b, v)-rot*z-s) < 1e-13
                assert abs(reflect(reflect(z, c, u), c, u)-z) < 1e-13
    print("affine product and involutions checked")


def phase():
    k = 1.4
    z, w = 0.12-2j, 3.1+0.71j
    x, y = 1+1.6j, -0.2-0.7j
    for j in range(57):
        d = cmath.exp(2j*cmath.pi*j/57)
        exponent = lambda x, y: 1j*k*(d.conjugate()*x+d*y)/2
        original = cmath.exp(exponent(x, y))
        reflected = cmath.exp(-exponent(reflect(x, z, d),
                                        reflect(y, w, d.conjugate()))).conjugate()
        ratio = reflected/original
        assert ratio.real > 0 and abs(ratio.imag) < 1e-11
    print("sign of the reflected wave checked")


def translation():
    # An entire toy solution of the translation identity.
    s, t = 1+0.4j, 0.3-0.5j
    f = lambda x, y: x*x+y*y+x*y
    B = lambda x, y: f(x+s, y+t)-f(x, y)
    for n in (1, 5, 31):
        x, y = -0.7+2j, -1.2+3j
        value = f(x+n*s, y+n*t)-sum(B(x+j*s, y+j*t) for j in range(n))
        assert abs(value-f(x, y)) < 1e-10
    print("translation formula checked")


if __name__ == "__main__":
    products()
    phase()
    translation()
