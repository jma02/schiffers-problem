"""Deterministic checks for the four paths and the harmonic comparison.

Run with Python 3. These sample formulas in Sections 2 and 3. They make
no numerical assumption about a scatterer or the unknown exterior map.
"""

from cmath import exp, log
from math import cos, isclose, log as ln, pi, sin


def check_paths():
    stem = 3.0
    count = 0
    for alpha in (0.001, 0.04, 0.2, pi/9):
        for horizontal in (-1, 1):
            for vertical in (-1, 1):
                arm = horizontal*sin(alpha) + 1j*vertical*cos(alpha)
                for distance in (0, 0.1, 1, 10, 100):
                    displacement = stem*horizontal + distance*arm
                    # Area factor from varying distance and rotation.
                    jacobian = (arm.conjugate() * (1j*displacement)).imag
                    assert isclose(jacobian, stem*sin(alpha)+distance, abs_tol=1e-12)
                for j in range(257):
                    angle = (pi/2)*j/256
                    z = horizontal*cos(angle) + 1j*vertical*sin(angle)
                    assert (horizontal/z).real >= -1e-14
                    assert (arm/z).real >= sin(alpha)-1e-14
                    angle = 2*alpha + (pi-4*alpha)*j/256
                    z = exp(1j*vertical*angle)
                    assert (arm/z).real >= sin(alpha)-1e-14
                    count += 1
    print(count, "pairs of sector directions checked")


def check_barrier():
    eps = 0.25
    last = 0
    for height in (4, 16, 64, 256):
        # height = log L. These choices keep beta L^(beta-1) below 2.
        beta = 1 + 0.25/height
        assert beta*exp((beta-1)*height).real < 2
        alpha = (pi/4)*(1-1/beta)
        lo, hi = beta*ln(eps/2), beta*height

        def barrier(radius, phi):
            w = radius*exp(1j*phi)
            p = (w.real*(1-2*phi/pi) + 2*w.imag/pi *
                 (hi-ln(radius)-exp(2*lo).real*(hi-lo)/radius**2))
            # Independent expression via real and imaginary parts
            # of holomorphic functions on the open half-annulus.
            q = w.real + (2/pi)*(hi*w-w*log(w)+exp(2*lo).real*(hi-lo)/w).imag
            assert abs(p-q) <= 1e-11*radius
            return p

        for j in range(257):
            phi = pi*j/256
            theta = 2*alpha + phi/beta
            for r in (exp(lo).real, exp(hi).real):
                p = barrier(r, phi)
                assert p/r <= abs(cos(phi))+1e-12
                assert p/r**(1/beta) <= 2*abs(cos(theta))+1e-12
        bottom = min(barrier((eps+(1-eps)*j/256)**beta, pi/2)
                     for j in range(257))
        assert bottom > last
        print("log L =", height, "minimum sampled middle value =", round(bottom, 5))
        last = bottom


if __name__ == "__main__":
    check_paths()
    check_barrier()
