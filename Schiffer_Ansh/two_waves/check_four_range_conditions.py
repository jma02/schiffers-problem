"""Check the finite algebra of the range and variation identities."""
from math import pi, sin, sqrt
import numpy as np


def atom_counts():
    # Columns denote B1, B2, L1, L2, suppressing the nonzero factors.
    for opposite, expected in ((False, 4), (True, 2)):
        loc = [2, 3, 0, 1] if not opposite else [1, 0, 0, 1]
        atom = np.eye(4)[:, loc]
        density = np.eye(4)[2:, :]
        assert np.linalg.matrix_rank(atom) == expected
        assert np.linalg.matrix_rank(np.vstack([atom, density])) == 4
        if opposite:
            cancel = np.array([[0, -1], [-1, 0], [1, 0], [0, 1]])
            assert not np.any(atom @ cancel)
            assert np.linalg.matrix_rank(density @ cancel) == 2
    print("Full, opposite and density-only ranks checked")


def identities():
    # Two columns stand for the two travelling total fields in the gap.
    count = 0
    for j in range(1, 21):
        W = np.array([[1+1j, 3-j*1j], [j, 2-1j], [3+4j, j*1j],
                      [2-1j, 1+3j], [2+1j, 1-1j]])
        assert np.linalg.matrix_rank(np.column_stack((W, W.conj()))) == 4
        k = 1+j/10
        for i in range(13):
            a = np.exp(2j*pi*i/13)
            c = np.array([a, a.conjugate()])
            w = W @ c
            B = -2*k*W.T @ w
            L = -2*k*W.conj().T @ w
            assert np.allclose(c.conj() @ L, -2*k*np.vdot(w, w))
            residual = c.conj() @ L-c @ B
            assert np.isclose(residual.real, -4*k*sum(w.imag**2))
            assert abs(residual) >= 4*k*sum(w.imag**2)-1.e-9
            # The backscatter and forward point terms cancel.
            z = np.array([j+1j*i, 3*i-7j])
            assert np.allclose(c.conj() @ z, c @ z[::-1])
            count += 1
    print("Standing-wave identities:", count)


def chord():
    for j in range(1, 1001):
        theta = pi*j/1000
        assert 1-1.e-15 <= theta/(2*sin(theta/2)) <= pi/2
    for n in (2, 3, 4, 5):
        k = sqrt(3)
        gamma = np.exp(1j*pi*(3-n)/4)*(k/(2*pi))**((n-3)/2)/(4*pi)
        flux = 2j*k*np.exp(1j*pi*(n-1)/4)*(2*pi/k)**((n-1)/2)
        assert np.allclose(gamma*flux, -1)
    print("Chord bound and fundamental-solution constants checked")


if __name__ == "__main__":
    atom_counts()
    identities()
    chord()
