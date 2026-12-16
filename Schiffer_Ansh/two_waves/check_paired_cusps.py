"""Normalization and model checks for paired-cusps-of-a-common-zero-curve.md."""
from cmath import exp, pi
from math import log, isclose


def poisson(z, a):
    return (1-abs(z)**2)/abs(z-a)**2


def chart():
    count = 0
    for i in range(16):
        a = exp(2j*pi*i/16)
        for r in (0, 0.5, 0.93):
            for j in range(24):
                z = r*exp(2j*pi*j/24)
                tau = 1j*(a+z)/(a-z)
                assert isclose(tau.imag, poisson(z, a), rel_tol=1e-11)
                q = exp(2j*pi*tau)
                assert isclose(-log(abs(q)), 2*pi*poisson(z, a), rel_tol=1e-10)
                count += 1
    return count


def splitting():
    # Pullback by z^n splits the point mass at 1 into n equal atoms.
    # With the second projection z^m, m dividing n, the masses on
    # common atoms obey the factor 1/2 exactly for n=2m.
    for m in range(1, 11):
        n = 2*m
        for j in range(20):
            z = 0.92*exp(2j*pi*j/20)
            roots = [exp(2j*pi*k/n) for k in range(n)]
            assert isclose(sum(poisson(z, a) for a in roots)/n,
                           poisson(z**n, 1), rel_tol=1e-10)
            joint = sum(poisson(z, a) for a in roots[::2])/n
            assert isclose(joint, 0.5*poisson(z**m, 1), rel_tol=1e-10)


def log_estimate():
    for i in range(20):
        for j in range(20):
            z = 0.045*i*exp(0.7j*j)
            w = 0.05*j*exp(0.6j*i)
            a, b = 2+i*1j, 1-j*1j
            d = 2-log(1-abs(z)**2)-log(1-abs(w)**2)
            lap = 4*(abs(a)**2/(1-abs(z)**2)**2+abs(b)**2/(1-abs(w)**2)**2)
            grad = 2*(a*z.conjugate()/(1-abs(z)**2)+b*w.conjugate()/(1-abs(w)**2))
            assert d*lap >= abs(grad)**2


if __name__ == "__main__":
    total = chart()
    splitting()
    log_estimate()
    print(total, "cusp chart tests, 200 atomic pullbacks and 400 derivative tests passed")
