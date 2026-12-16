"""Rational checks for equal-disks-in-a-thin-layer.md."""
from fractions import Fraction as Q


def check():
    # Assume epsilon/c <= 1/4. Distance squared to another center
    # in units of epsilon^2, with center separation >= 2 epsilon.
    ratio = Q(1, 4)
    assert 1+4*(1-ratio) > (1+Q(1, 4))**2

    # In the strip suppose c >= 1, epsilon <= lambda/16,
    # lambda <= 1/4. Then r >= c/2, c/r <= 2. For |lambda*y|<1,
    # |tan(lambda*y)| <= 2 since cos(lambda*y) >= 1/2.
    # Divide each exponential supersolution's residual by
    # lambda^2 times the positive supersolution.
    mu_ratio = Q(1, 3)
    eps_ratio = Q(1, 16)
    upper = -1 + 4*mu_ratio**2 + 4*eps_ratio + eps_ratio**2
    assert upper < 0
    print("Scaled residual upper bound:", upper)

    # Angle of a nearest neighbor is irrelevant for the cap.
    # Check squared distance at several radii, including tangency.
    for r in (4, 10, 1000):
        for dist in (2, Q(2001, 1000), 3, 5):
            cosine = 1 - dist**2/Q(2*r*r)
            for side in (-1, 1):
                sq = r*r+(r+side)**2-2*r*(r+side)*cosine
                assert sq == 1+Q(r+side, r)*dist**2
                assert sq > Q(25, 16)


if __name__ == "__main__":
    check()
