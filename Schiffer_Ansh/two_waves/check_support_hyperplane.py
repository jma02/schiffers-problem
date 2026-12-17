"""Checks for the support hyperplane proof. Requires numpy."""
from math import sqrt, sin, cos, pi
import numpy as np


def hessian():
    count = 0
    for m in (1, 2, 3, 4, 6, 9):
        i = np.arange(1, m+1, dtype=float)
        z = np.cos(np.outer(i, i)/2.1)+.15*np.outer(np.sin(i), np.cos(i))
        S = np.diag(.4+.09*i) + z.T@z/m
        vals, vecs = np.linalg.eigh(S)
        root = (vecs*np.sqrt(vals))@vecs.T
        for angle in (0., .4, .82, 1.23):
            beta = cos(angle)
            u = sin(angle)*np.cos(1.2*i)/np.linalg.norm(np.cos(1.2*i))
            omega = np.r_[u, beta]
            G = beta*np.eye(m)+np.outer(u, u)/beta
            lam = np.linalg.eigvalsh(root@G@root)
            for tilt in (-.17, .08, .22):
                # Rotate the graph coordinates relative to the host normal.
                frame = np.eye(m+1)
                frame[0, 0] = frame[-1, -1] = cos(tilt)
                frame[0, -1] = sin(tilt)
                frame[-1, 0] = -sin(tilt)
                N = frame[:, -1]
                T = frame[:, :-1]
                xi = T.T@omega
                gamma = sqrt(1-xi@xi)
                assert np.allclose(T@xi+gamma*N, omega)
                DW = T-np.outer(N, xi)/gamma
                A = DW[:-1, :]
                assert np.isclose(abs(np.linalg.det(A)), beta/gamma)
                assert np.allclose(DW.T@DW, A.T@(G/beta)@A)
                for v in (-.38/lam[-1], 0., .025, .7):
                    H = np.linalg.inv(np.linalg.inv(S)+2*v*G)
                    assert np.all(np.linalg.eigvalsh(H) > 0.)
                    dr = np.vstack([2*beta*H, -2*u@H])
                    dv = (2*v/beta)*u@H
                    dq = np.vstack([np.linalg.solve(S, H), np.zeros(m)])
                    dq += np.outer(omega, dv)+v*dr
                    assert np.allclose(dq, np.eye(m+1, m))
                    M = np.block([[2*beta*S, -A], [-A.T, -v*DW.T@DW]])
                    assert np.sum(np.linalg.eigvalsh(M) > 0.) == m
                    product = np.prod(1+2*v*lam)
                    target = (-1)**m*(beta/gamma)**2*product
                    assert abs(np.linalg.det(M)/target-1.) < 1.e-10
                    k = 194.
                    pre = -1j*k**(m-1)/(2*(2*pi)**m)
                    coefficient = pre*(-2j*k*beta/gamma)*(2*pi/k)**m
                    assert abs(coefficient/sqrt(abs(target))+1/sqrt(product)) < 1.e-11
                    count += 1
    print("Dimension, tilted frame, ray derivative, Hessian and amplitude:", count)


def missed_sign():
    # Reversing two directions can preserve both the determinant and its sign.
    for m in (2, 3, 5, 9):
        factors = np.array([-2., -1./(2*.5**(m-2))]+[.5]*(m-2))
        S = np.diag((1-factors)/2)
        v = -1.
        assert np.allclose(np.linalg.det(np.eye(m)+2*v*S), 1.)
        H = np.linalg.inv(np.linalg.inv(S)+2*v*np.eye(m))
        assert np.sum(np.linalg.eigvalsh(H) < 0.) == 2
    print("Positive determinant with two reversed directions excluded by (11)")


def shells():
    for m in (1, 2, 3, 5, 10):
        for k in (4, 70, 3000):
            radii = 2.**np.arange(-55, 0)
            cost = np.sum(k**(m+1)*radii**(m+2)/(1+k*radii)**(m+4))
            assert k*cost < 3
    print("Dyadic trace error scales passed")


if __name__ == "__main__":
    hessian()
    missed_sign()
    shells()
