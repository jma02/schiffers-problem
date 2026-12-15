"""Finite algebra and spectral checks. Uses only the standard library."""
from fractions import Fraction as F


def energy():
    # For J(a,a)=0, J(a,h)=z and J(h,h)=-pocket-interior.
    # Use a non-real z and t to detect conjugation mistakes.
    tested = 0
    for z in [0.0, 1j, 2.0+4j, 1.5-0.75j]:
        for t in (0.75, 0.05j, -0.7-0.45j, 2.e-4+1.e-4j):
            for pocket in (0., 3.):
                for interior in (-8., -1., 0., 1., 6.):
                    a, h = -1/t, 1/t
                    first = (a*h.conjugate()*z+h*a.conjugate()*z.conjugate()
                             -abs(h)**2*(pocket+interior))
                    total = first+pocket/abs(t)**2+interior/abs(t)**2
                    assert abs(total*abs(t)**2+2*z.real) < 1.e-11
                    tested += 1
    print(tested, "quotient identities with positive and negative interior energy")


def square():
    # Side pi. All Dirichlet eigenvalues m^2+n^2 are integers.
    # A half-integer lies outside the spectrum regardless of how many
    # eigenvalues lie below. Count all lower modes, including multiplicity.
    k2 = F(801, 2)
    lam = [i*i+j*j for i in range(1, 22) for j in range(1, 22)]
    assert 22**2 > k2 and min(abs(x-k2) for x in lam) == F(1, 2)
    below = sum(x < k2 for x in lam)
    assert below > 250
    # A superposition can have zero diagonal energy without being a mode.
    a, b = 20**2, 20**2+1
    assert a in lam and b in lam
    assert (a-k2)+(b-k2) == 0 and (a-k2)**2+(b-k2)**2 > 0
    print("Square of side pi:", below, "lower modes at k^2 =", k2,
          "and no eigenvalue at k^2.")


if __name__ == "__main__":
    energy()
    square()
