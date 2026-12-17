"""Tests of individual identities used for the critical circle.
These calculations do not assert existence of any matching obstacles.
"""
import numpy as np


def check_resolvent():
    # Dirichlet finite difference form with two interval components.
    n = 45
    k = (n+1)**2*(2*np.eye(n)-np.eye(n, k=-1)-np.eye(n, k=1))
    k[20, 21] = k[21, 20] = 0.
    h = np.linalg.solve(k, np.ones(n))
    u = np.sin(np.arange(n)*0.74)
    for eps in (1., .1, .01, .001):
        z = np.linalg.solve(np.eye(n)+eps*k, u)
        assert np.max(abs(z)-h/eps) < 1e-10
        assert (np.linalg.norm(z-u)**2+eps*z@k@z
                <= eps*u@k@u+1e-9)
    print("Poisson comparison and minimizing inequality passed")


def check_logarithm():
    for L in (38., 40., 90.):
        for b in (12., 25.):
            a = b*.78
            r = np.linspace(a, b, 37)
            # Exact annular harmonic function with boundary values 0,1.
            value = np.log(r/a)/np.log(L/a)
            assert np.allclose(value, 1-np.log(L/r)/np.log(L/a))
            assert value[-1] > 0
    print("Annular harmonic comparison passed")


def check_band():
    # Product of first Dirichlet modes on a sector and (p,p+pi).
    # Direct integration of derivatives of v=w/sqrt(r).
    p = 34.47097
    r = p+(np.arange(65536)+.5)*np.pi/65536
    f, df = np.sin(r-p), np.cos(r-p)
    mass = np.mean(f*f)
    for ell in (np.pi/3, np.pi, 1.999*np.pi, 2*np.pi):
        nu = np.pi/ell
        direct = np.mean((df-.5*f/r)**2+(nu*f/r)**2)
        transformed = np.mean(df**2+(nu**2-.25)*(f/r)**2)
        assert abs(direct-transformed) < 2e-12
        if ell < 2*np.pi:
            assert transformed > mass
        else:
            assert abs(transformed-mass) < 1e-14
    print("Endpoint radial energy, angular strictness and full cut passed")


if __name__ == "__main__":
    check_resolvent()
    check_logarithm()
    check_band()
