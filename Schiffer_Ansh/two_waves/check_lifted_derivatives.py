"""Finite checks for all-derivatives-at-limiting-pairs.md. Standard library."""
import math
import cmath


def signed_rectangles():
    def distance(v, q):
        t = max(0, min(1, -(v/(q-v)).real))
        return abs(v+t*(q-v))

    a = 0.0005
    smallest = 1
    for j in range(1001):
        v = cmath.exp(2j*math.pi*j/1001)/100
        for sign in (-1, 1):
            q = max((sign*0.8+0.2j, sign*0.8-0.2j),
                    key=lambda r: distance(v, r))
            clearance = distance(v, q)-math.sqrt(2)*a*abs(q-v)
            assert clearance > 0
            smallest = min(smallest, clearance)
            for x in (-a, 1):
                for y in (-a, a):
                    image = v+(x+1j*y)*(q-v)
                    assert abs(image) < 2
                    assert sign*image.real > (0.75 if x == 1 else -1/16)
    print("signed rectangle clearance exceeds %.6f" % smallest)


def projection():
    # Delta Q = G_0 Delta z + error. Model scalar condition x+2y=0
    # perturbed by a quadratic error, read in the normal direction.
    normal = (1+2j)/math.sqrt(5)
    for s in (0.1, 0.01, 0.001):
        dz = s*1j*normal+s*s*normal
        assert abs((dz*normal.conjugate()).real) <= 1.001*s*abs(dz)
        for fraction in (0.001, 0.3, 1):
            # A straight ascending segment cannot hit with a second
            # endpoint in the vertical cone, even after an initial rise.
            for rise in (0.0, 0.016, 0.7):
                segment = fraction*(0.9+1j)
                assert (segment.imag+rise) > (abs(segment)+rise)/2
    print("projection and ascending segments checked")


def flux():
    for z in (1+2j, -0.3+0.7j, 0.3-0.4j):
        for dz in (1, 1j, 0.6-0.8j):
            # S=z^2*bar(z)+exp(W(z)), W=z^2
            sx = 2*z*z.conjugate()
            sy = z*z
            wterm = 2*z*cmath.exp(z*z)
            ds = (sx+wterm)*dz+sy*dz.conjugate()
            uz = sx+sy.conjugate()+wterm
            assert abs(uz*dz-(ds-sy*dz.conjugate()
                              +sy.conjugate()*dz)) < 1e-12
            normal = -1j*dz
            flux_direct = 2*((sx+wterm)*normal+sy*normal.conjugate()).real
            assert abs(flux_direct-2*(uz*dz).imag) < 1e-12
    print("differential identity and outward normal sign checked")


if __name__ == "__main__":
    signed_rectangles()
    projection()
    flux()
