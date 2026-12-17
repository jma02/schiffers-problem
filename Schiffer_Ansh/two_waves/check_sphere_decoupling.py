"""Checks of the limiting mechanisms. Models, not matching obstacle pairs."""
from math import comb
import mpmath as mp
import numpy as np

mp.mp.dps = 40


def shell(n, l):
    # A positive delta shell at r=1 with strength b has derivative jump b*u.
    nu = mp.mpf(n)/2-1+l
    alpha = mp.besseljzero(nu, 1)
    multiplicity = comb(l+n-1, n-1)-(comb(l+n-3, n-1) if l >= 2 else 0)
    last = 1
    for b in (100, 1000, 10000):
        def det(z):
            return b*mp.besselj(nu, z)*mp.hankel1(nu, z)-2j/mp.pi
        z = mp.findroot(det, alpha*(1-1/b))
        err = abs(z-alpha)
        assert err < last and z.imag < 0
        assert abs(det(z)) < mp.mpf('1e-28')
        last = err
    assert abs(b*(z-alpha)/alpha+1) < mp.mpf('.003')
    print(f"n={n}, l={l}: pole tends to {float(alpha):.6f}, multiplicity {multiplicity}")


def matrices():
    # Two inner modes and an exterior variable coupled via one trace.
    # A large penalty enforces zero trace. Test the finite-rank reduction.
    P = np.array([[4., 0., 0., 0.], [0., 4., 0., 0.]])
    for z in (2, 2+.1j, 2-.1j):
        old = 1
        for b in (10, 100, 1000, 10000):
            A = np.array([[4-z*z, 0, 1, 0], [0, 4-z*z, 2, 0],
                          [1, 2, b+4, 1], [0, 0, 1, 6-1j*z]], dtype=complex)
            B = A + P.T@P
            F = np.eye(2)-P@np.linalg.solve(B, P.T)
            assert abs(np.linalg.det(A)-np.linalg.det(B)*np.linalg.det(F)) < 1e-8
            ideal = np.eye(2)*(4-z*z)/(20-z*z)
            err = np.linalg.norm(F-ideal)
            assert err < old and err < 1/b
            old = err
    print("Reduced matrices approach the direct sum including at a repeated zero")


if __name__ == "__main__":
    for n, l in [(3, 2), (4, 0), (4, 1), (6, 1), (7, 2)]:
        shell(n, l)
    matrices()
