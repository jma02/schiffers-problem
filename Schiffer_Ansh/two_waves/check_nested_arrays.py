"""Finite checks for nested-arrays-at-arbitrary-multiplicity.md."""
from fractions import Fraction as F
from math import exp, log


def growth():
    # Common center. After inverting, the signed leading sum has weight 1.
    # The smaller terms have zero logarithmic rate in inverse radius.
    alpha, beta = 0.8, 0.15
    for coeff in ((2,-1), (10,-5,-4), (-3,6,-1,-1)):
        assert sum(coeff) == 1
        for n in (100, 200, 400):
            terms = [exp(n*alpha)+j*exp(beta*n**0.5)
                     for j, _ in enumerate(coeff)]
            rate = log(abs(sum(x*y for x, y in zip(terms, coeff))))/n
            assert abs(rate-alpha) < 1e-9
    print("same signed coefficient survives cancellation in the model")


def holes():
    # For m earlier isolated centers, keep the new center in every
    # preceding punctured neighborhood by using geometric step lengths.
    for m in range(1, 18):
        centers = [F(0)]
        holes = [F(1)]
        for _ in range(m):
            c = centers[-1] + holes[-1]/4
            assert all(0 < c-x < h for x,h in zip(centers, holes))
            centers.append(c)
            holes.append(holes[-1]/8)
        assert len(centers) == m+1
    print("successive choices avoid all earlier marked centers")


def geometry():
    # Geometry alone permits this sequence. Each disk is given by a real
    # center and radius. The new stationary disk never meets the smaller
    # disk about 0. No claim of matching, or of any center-rate property.
    root = (F(0), F(1))
    permanent = []
    for _ in range(20):
        c, r = root
        fixed = (c+r/2, r/8)
        new = (c, r/4)
        for b,t in (fixed, new):
            assert abs(c-b) + t < r
        assert abs(fixed[0]-new[0]) > fixed[1]+new[1]
        for b,t in permanent:
            assert abs(fixed[0]-b) > fixed[1]+t
            assert abs(new[0]-b) > new[1]+t
        permanent.append(fixed)
        root = new
    print(len(permanent), "persistent disks, remaining radius", float(root[1]))


if __name__ == "__main__":
    growth()
    holes()
    geometry()
