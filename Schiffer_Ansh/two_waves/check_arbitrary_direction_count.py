"""Finite checks for the arbitrary-direction count. Dependencies: numpy, mpmath."""
from fractions import Fraction
import numpy as np
import mpmath as mp

mp.mp.dps = 80


def matrix_element(a, b):
    # integral of sin(a x) times d/dx sin(b x) on [0,pi].
    def s(t):
        return Fraction(1-(-1)**abs(t), t) if t else Fraction()
    return b*(s(a+b)+s(a-b))/2


def equal_modes():
    modes = [(i, j) for i in range(1, 21) for j in range(1, 21) if i*i+j*j == 325]
    assert len(modes) == 6
    for a, b in modes:
        for c, d in modes:
            assert matrix_element(a, c)*(b == d) == 0
            assert matrix_element(b, d)*(a == c) == 0
    assert matrix_element(2, 1) == Fraction(4, 3)
    print("All first derivative matrix elements vanish on six square modes")


def inverse():
    # Repeated projected frequencies are allowed even for different directions.
    for roots in [['0.3','-0.1','0.3','0.1','0.8'], ['0.5']*9,
                  ['0.5','0.5000000000000001','0.7','-0.6','-0.4']]:
        roots = [1j*mp.mpf(v) for v in roots]
        coef = [mp.mpc(1)]
        for r in roots:
            coef = [a-r*b for a, b in zip(coef+[0], [0]+coef)]
        for r in roots:
            val = -mp.polyval(coef[:-1], r)/coef[-1]
            assert abs(r*val-1) < mp.mpf('1e-65')
    print("Polynomial inverse passed for repeated and nearly coincident projections")


def translated_span():
    for ell in [1, 2, 3]:
        m = 4*ell+1
        for phase in (0.33, 0.71):
            t = np.arange(m, dtype=float)
            # Unit vectors outside a single affine plane, from a spherical spiral.
            z = 0.25+0.65*t/m
            h = np.sqrt(1-z*z)
            D = np.column_stack((h*np.cos(2.4*t+phase), h*np.sin(2.4*t+phase), z))
            assert np.linalg.matrix_rank(D[1:]-D[0]) == 3
            diff = np.linalg.norm(D[:, None, :]-D[None, :, :], axis=2)
            diff[np.diag_indices(m)] = 1
            gram = 3*(np.sin(diff)-diff*np.cos(diff))/diff**3
            np.fill_diagonal(gram, 1)
            B = np.linalg.cholesky(gram).T
            S = B @ np.diag(np.exp(1j*D@np.array([0.,125.,357.]))) @ np.linalg.inv(B)
            T = B @ np.diag(1j*z) @ np.linalg.inv(B)
            _, sigma, vh = np.linalg.svd(S)
            assert abs(sigma[m//2]-1) < 2e-6
            good = vh.conj().T[:, :2*ell+1]
            # W is the kernel of C in the orthonormal coordinates.
            C = np.exp(1j*(1+np.arange(ell)[:, None])*(phase+t)[None, :])
            constraints = np.vstack((C, C@np.linalg.inv(T)))
            _, _, vh2 = np.linalg.svd(constraints@good, full_matrices=True)
            Q = good@vh2[-1].conj()
            assert np.linalg.norm(C@Q) < 1e-7
            assert np.linalg.norm(C@np.linalg.solve(T, Q)) < 1e-7
            assert np.linalg.norm(S@Q) >= 1-2e-6
    print("Translated trial spaces intersect both constraints for m=5,9,13")


def cubes():
    for n in range(2, 21):
        neighbors = 3**n
        coeff = Fraction(1, 2*neighbors)
        assert neighbors*coeff == Fraction(1, 2)
        assert neighbors*coeff**2 <= Fraction(1, 4)
    assert 0.25 + 1/np.pi**2 < 1
    print("Both summation factors and the injectivity inequality passed")


if __name__ == '__main__':
    equal_modes()
    inverse()
    translated_span()
    cubes()
