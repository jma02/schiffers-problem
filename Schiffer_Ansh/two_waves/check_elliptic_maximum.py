"""Finite interval Dirichlet checks of the maximal and truncation inequalities."""
import numpy as np


def check(n, shift):
    x = np.arange(1, n+1)/(n+1)
    A = 2*np.eye(n)-np.eye(n, k=1)-np.eye(n, k=-1)
    a = (1.2+np.cos(shift+11*x))**2
    f = np.exp(-4000*(x-0.35)**2)+0.02*(np.sin(6*x+shift))**2
    G = np.linalg.inv(A)
    levels = np.power(2., np.arange(-4, 9))
    P = np.array([np.linalg.solve(A+np.diag(a/r**2), f) for r in levels])
    for threshold in (0.001, 0.01, 0.08, 0.5, 1.1, 2.4):
        u = np.maximum(0, np.max(P-threshold*levels[:, None]**2, axis=0))
        positive = u > 0
        assert np.all(-A@u >= threshold*a*positive-f-1e-10)
        assert np.all(threshold*(G@(a*positive)) <= G@f+1e-8)
    for i, r in enumerate(levels):
        # Build a discrete counterpart of |W-W_c|^2 with Laplacian 4f.
        # The affine correction makes it nonnegative and zero at c.
        y = np.zeros(n+2)
        c = n//2+1
        y[c+1] = y[c-1] = 2*f[c-1]
        for sign in (1, -1):
            j = c+sign
            while 1 <= j <= n:
                y[j+sign] = 2*y[j]-y[j-sign]+4*f[j-1]
                j += sign
        assert np.min(y) >= -1e-12
        for h in (0.2, 1, 10, 100):
            j = (y+4*np.pad(P[i], 1))/h
            assert np.all(np.diff(np.minimum(j, 1), n=2) <= a/r**2+1e-10)


if __name__ == "__main__":
    for n in (12, 21, 40):
        for shift in (0, 0.6, 1.3, 2.8):
            check(n, shift)
    for e in (0.1, 0.01, 1e-4):
        for t in np.linspace(1, 2, 32):
            assert 4*e**6*(t/e)**2/e**2+e**2/(4*t**2) <= 16.25*e**2+1e-14
    print("72 discrete maximal tests, 624 truncations and 96 scale bounds passed")
