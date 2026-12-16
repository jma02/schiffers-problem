"""Checks for nearest-disk-at-variable-radii.md. Requires mpmath."""
import cmath
import math
import mpmath as mp

mp.mp.dps = 45


def cylindrical_kernel():
    # Verify the inverse after transforming the time variable. The two
    # one-sided exponential transforms are computed by quadrature.
    for alpha in (mp.mpf("2.5"), mp.mpf("7.5")):
        for n in (0, 1, 3, 7, 8, 11):
            def g(t):
                if n == 0:
                    return t*mp.exp(-alpha*t) if t > 0 else 0

                def E(d):
                    if d > 0:
                        return mp.exp(-d*t) if t > 0 else 0
                    return -mp.exp(-d*t) if t < 0 else 0
                return (E(alpha-n)-E(alpha+n))/(2*n)
            freq = mp.mpf("0.37")
            transform = mp.quad(lambda t: g(t)*mp.exp(-1j*freq*t),
                                [-mp.inf, 0, mp.inf])
            residual = transform*((alpha+1j*freq)**2-n*n)-1
            assert abs(residual) < mp.mpf("1e-35")
    print("cylindrical inverse checked across both sides of the cutoff")


def depths():
    r = mp.mpf(42)
    errors = []
    for ell in (500, 2000, 8000):
        row = []
        for j in (1, -1, 20, -20):
            n = ell+j
            H = mp.hankel1 if j > 0 else mp.hankel2
            ref = H(n, r)
            for d in (mp.mpf("0.13"), mp.mpf(1)/ell):
                exact = H(n, r*mp.exp(d))/ref
                row.append(abs(exact*mp.exp(n*d)-1)/d)
        errors.append(max(row))
    print("maximum normalized depth errors", [mp.nstr(x, 8) for x in errors])
    assert all(y < x/2 for x, y in zip(errors, errors[1:]))


def poisson():
    # Shifted poles are separated in (angle, depth), even when two
    # projected angles coincide.
    nodes = [(0, 1.2, 1), (0, 3.5, 2), (4.1, 1.7, 1.4), (-3.3, 2.8, 0.8)]
    errors = []
    for N in (20, 40, 80, 160):
        def circular(x):
            return sum(w/N*math.sinh(v/N)/(math.cosh(v/N)-math.cos((x-u)/N))
                       for u, v, w in nodes)

        def line(x):
            return sum(2*w*v/((x-u)**2+v*v) for u, v, w in nodes)

        def power(l):
            return sum(w/N*cmath.exp(-l*(v+1j*u)/N) for u, v, w in nodes)

        freq = [power(l) for l in range(35*N+1)]
        errors.append(max(abs(circular(x)-circular(0)-line(x)+line(0))
                          for x in (-2, 0.3, 1.9, 5)))
        for x in (-2, 0.3, 1.9, 5):
            partial = freq[0]+2*sum((f*cmath.exp(1j*l*x/N)).real
                                    for l, f in enumerate(freq[1:], 1))
            assert abs(partial-circular(x)) < 1e-10
        assert abs(circular(1.9)-circular(0)) > 0.2
    print("scaled kernel difference errors", [round(x, 12) for x in errors])
    assert all(y < x/8 for x, y in zip(errors, errors[1:]))


if __name__ == "__main__":
    cylindrical_kernel()
    depths()
    poisson()
