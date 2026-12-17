"""Spot checks of the recurrence and the two-height determinant comparison."""
import mpmath as mp
import numpy as np


def radial():
    mp.mp.dps = 48
    for n in [3, 4, 7, 12]:
        nu = mp.mpf(n)/2-1
        k = mp.besseljzero(nu+(2 if n == 3 else 1), 1)
        for z in (k, k+.03j, k-.03j):
            H = lambda l: mp.hankel1(nu+l, 3*z)
            for l in (0, 1, 24, 50):
                ratio = H(l-1)/H(l)
                nxt = 1/(2*(l+nu)/(3*z)-ratio)
                assert abs(nxt-H(l)/H(l+1)) < mp.mpf('1e-32')
                u = lambda r: r**(-nu)*mp.hankel1(nu+l, r*z)
                slope = mp.diff(u, 3)/u(3)
                assert abs(slope+mp.mpf(l+n-2)/3-z*ratio) < mp.mpf('1e-32')
                if mp.im(z) >= 0:
                    assert mp.im(slope) > 0
    print("Outgoing radial derivative, sign and order recurrence passed")


def matrix_test():
    # Complex symmetric dissipative matrices, including defective double roots.
    k = 0  # coordinates centered at the real frequency
    N = np.array([[1, 1j], [1j, -1]], dtype=complex)
    assert np.linalg.norm(N@N) == 0
    for r in (1, 2, 3, 4):
        for delta in (1e-5, 1e-7, 1e-9):
            T = np.diag(np.array([k-.2j]*(r+3)))
            T[:r, :r] = (k-2j*delta)*np.eye(r)
            for j in range(0, r-1, 2):
                T[j:j+2, j:j+2] += delta*N
            assert np.max(np.linalg.eigvalsh(T.imag)) < 0
            F = lambda y: (k+1j*y)*np.eye(len(T))-T
            assert np.linalg.norm(F(0)[:, :r], 2) <= 4*delta
            height = delta**.5
            low, high = [np.linalg.svd(F(y), compute_uv=False)
                         for y in (delta, height)]
            assert np.min(high) >= height
            assert np.all(high/low >= .5)
            assert np.all(high[-r:]/low[-r:] >= height/(5*delta))
            ratio = abs(np.linalg.det(F(height))/np.linalg.det(F(delta)))
            predicted = ((height+2*delta)/(3*delta))**r
            predicted *= ((height+.2)/(delta+.2))**3
            assert np.isclose(ratio, predicted, rtol=1e-10)
            assert ratio >= (height/(5*delta))**r/8
    print("Two-height comparison passed for 1-4 modes and repeated poles")


if __name__ == "__main__":
    radial()
    matrix_test()
