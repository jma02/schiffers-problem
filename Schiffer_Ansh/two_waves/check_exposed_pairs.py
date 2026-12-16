"""Geometric checks for finite-pairs-for-connected-obstacles.md."""
import cmath
import math


def dot(v, w):
    return (v*w.conjugate()).real


def collar():
    # Rim of a unit disk internally tangent to the supporting line.
    # Ray center a-r0*n is near the supporting point, not the disk center.
    for r0 in (0.01, 0.05, 0.1):
        r1 = 1.05*r0
        for j in range(-20, 21):
            s = 0.01*j
            direction = cmath.exp(1j*s)
            b = (1-r0)*direction.real
            r = (2*r0-r0*r0)/(math.sqrt(b*b+2*r0-r0*r0)+b)
            assert abs(abs(1-r0+r*direction)-1) < 1e-13
            assert r < r1 and r1*math.cos(s) > r0
    print("collar exits past a single supporting point checked")


def strip():
    def det(v, w):
        return (v.conjugate()*w).imag
    for j in range(50):
        direction = cmath.exp(2j*math.pi*j/50)
        for radius in (0.1, 10, 100):
            for speed in (0, 0.13-0.23j, 0.49j):
                for turn in (-4.3, 0, 3.9):
                    dr = direction+speed+1j*radius*turn*direction
                    ds = 1j*radius*direction
                    jacobian = det(dr, ds)
                    assert abs(jacobian-radius*(1+dot(speed, direction))) < 1e-9
                    assert jacobian > radius/2
            # The outward half of any line through an exterior point
            # stays strictly past the separating line with normal 1.
            v = direction if direction.real >= 0 else -direction
            assert (0.01+1j+radius*v).real > 0
    print("strip Jacobian and free half-line checked")


if __name__ == "__main__":
    collar()
    strip()
