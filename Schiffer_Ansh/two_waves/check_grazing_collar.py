"""Sanity checks for two-sided-clearance-through-grazing.md.

The disk test uses mpmath. These are numerical and algebraic diagnostics,
not a proof of a lower bound for the scattering problem.
"""
from cmath import exp, sqrt, phase
from math import pi, log
from fractions import Fraction


def contour():
    worst = 1e10
    for sign in (-1, 1):
        for j in range(-140, 141):
            y = sign * 10.0**(j / 20.)
            w = 1 + (1 - .5j) * y
            ratio = (-1 - .75j) / (1 + sqrt(w))
            derivative = 1j * (1 - .5j) * (1 - sqrt(w))
            assert abs(derivative - y * ratio) < 1e-14 * (1+abs(derivative))
            for ang in (-.03, 0., .03):
                airy_angle = phase(w) - pi / 3 + 2 * ang
                assert abs(airy_angle) < .75 * pi
                margin = -(ratio * exp(3j * ang)).real * (1+abs(y)**.5)
                worst = min(worst, margin)
    assert worst > .3
    print("Smallest sampled contour margin", round(worst, 4))


def exponents():
    # For h*g the (ell,m,j) term has power h^(3*n) Z^(1-ell-3*j).
    for ell in range(6):
        for m in range(6):
            for j in range(6):
                n = ell + m + j
                z_power = 1 - ell - 3*j
                assert 1 + 2*ell + 3*m - z_power == 3*n
                assert z_power >= 1 - 3*n
    assert Fraction(-5*5 + 1, 6) == -4
    for exponent in (9, 15, 24, 36, 60):
        k = 10.**exponent
        h = k**(-1/3)
        L = 4.
        gamma = L*h**(-2)*log(k)
        gap = gamma**2 / ((k*k + gamma**2)**.5 + k)
        assert gap >= .4*L**2*log(k)**2/h
        assert abs(k*h*h/gamma / (h/(L*log(k))) - 1.) < 1e-13
        assert abs(gamma*h*h/(L*log(k)) - 1.) < 1e-13
    print("Current exponents and frequency scales passed")


def disk():
    import mpmath as mp

    def cylindrical(x, count):
        # Evaluate J downwards and Y upwards. Normalize J by its even sum.
        last = count + 100
        J = [mp.mpf(0)]*(last + 2)
        J[last] = mp.mpf(1)
        for n in range(last, 0, -1):
            J[n-1] = (2*n/x)*J[n] - J[n+1]
        norm = J[0] + 2*mp.fsum(J[2::2])
        J = [a/norm for a in J[:count+1]]
        Y = [mp.bessely(n, x) for n in range(2)]
        for n in range(1, count):
            Y.append((2*n/x)*Y[n] - Y[n-1])
        for n in (0, count//2, count):
            known = mp.besselj(n, x)
            assert abs(J[n]/known-1) < mp.mpf('1e-28')
        return J, Y

    with mp.workdps(45):
        for k in (24, 80, 256):
            h = mp.root(mp.mpf(1)/k, 3)
            count = k + int(14/h) + 28
            J, Y = cylindrical(mp.mpf(k), count)
            # Plane wave points right. The polar angle has cos(theta)=-beta.
            betas = (-h/2, 0, h/2, h, min(3*h, 1), 1)
            angles = [mp.acos(-beta) for beta in betas]
            factors = [[(2 if n else 1)*1j**(n%4)*mp.cos(n*theta)
                        for n in range(count+1)] for theta in angles]
            ratios = []
            for T in (-.5, -.1, -.001, .001, .1, .5):
                rho = h*h*T
                j, y = cylindrical(k*(1-rho), count)
                field = [1j*(j[n]*Y[n]-J[n]*y[n])/(J[n]+1j*Y[n])
                         for n in range(count+1)]
                for beta, modes in zip(betas, factors):
                    terms = [a*b for a, b in zip(modes, field)]
                    val = mp.fsum(terms)
                    assert abs(val-mp.fsum(terms[:-10])) < mp.mpf('1e-14')
                    ratios.append(float(abs(val)*(abs(beta)+h)**2/abs(rho)))
            print("Disk k=%d, min scaled modulus over %d samples %.6g"
                  % (k, len(ratios), min(ratios)))
            assert min(ratios) > .025


if __name__ == "__main__":
    contour()
    exponents()
    disk()
