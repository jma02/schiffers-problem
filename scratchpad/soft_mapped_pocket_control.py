"""Independent controls for mapped pockets, their first doublet and angular tails."""

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.special import hyp0f1, jn_zeros, jv


def dipole_pencil(degree, radial, e):
    # On the disk, q+e*q^2=t gives the right lobe in translated coordinates.
    q0 = jn_zeros(1, 1)[0]
    nodes, weights = np.polynomial.legendre.leggauss(40)
    r = (1+nodes[:, None])/2
    theta = 2*np.pi*np.arange(112)/112
    t = r*np.exp(1j*theta)
    q = 2*t/(1+np.sqrt(1+4*e*t))
    inv = 1/(1+2*e*q)
    quad = np.sqrt(weights[:, None]*r*np.pi/len(theta))
    blocks = []
    for odd in (False, True):
        columns, energy = [], []
        for m in range(int(odd), degree+1):
            angular = np.sin(m*theta) if odd else np.cos(m*theta)
            for root in jn_zeros(m, radial):
                norm = np.sqrt(np.pi*(2 if m == 0 else 1)/2)*abs(jv(m+1, root))
                columns.append((quad*jv(m, root*r)*angular/norm).ravel())
                energy.append(root**2)
        basis = np.stack(columns, axis=1)
        assert np.linalg.norm(basis.T @ basis-np.eye(len(energy))) < 5e-12
        blocks.append((basis, np.diag(energy), int(not odd)))

    def pair(s):
        rho = abs(((1+3*s*q*q)*inv).ravel())**2
        return np.array([eigvalsh(K, V.T @ (rho[:, None]*V), subset_by_index=(j, j))[0]
                         for V, K, j in blocks])

    def split(s):
        ev, od = pair(s)
        return od-ev

    step = 1e-5
    ds = (split(step)-split(-step))/(2*step)
    unpinned = split(0.)
    s = brentq(split, -0.04, 0.04, xtol=1e-13)
    common = pair(s).mean()
    if e == 0:
        assert abs(ds-2*q0**2) < 4e-6 and abs(s) < 2e-12
    else:
        assert 0.7 < -s/e**2 < 1.3 and unpinned > 0.05
    print(f"disk pencil D={degree} radial={radial} e={e:g}: "
          f"s/e^2={s/e**2 if e else 0:.7f}, split0={unpinned:.6g}, "
          f"split slope={ds:.7f}, common={common:.8f}")
    return s, common


def fractional_germ():
    e, s = 1/12, -0.007
    # A circuit around the root q=0 permutes the two reciprocal roots.
    q = 0.08*np.exp(2j*np.pi*np.arange(513)/512)
    disc = 1+4*e/(q+e*q*q)
    sqrt_lift = np.sqrt(abs(disc))*np.exp(0.5j*np.unwrap(np.angle(disc)))
    h = (sqrt_lift-1)/(2*e)
    S = h+s*h**3
    other = -h[0]-1/e
    gap = abs(S[-1]-S[0])
    assert max(abs((q+e*q*q)*(h+e*h*h)-1)) < 2e-13
    assert abs(S[-1]-(other+s*other**3)) < 2e-11 and gap > 1
    print(f"lifted Schwarz value after one circuit: |change|={gap:.5f}")


def critical_rows():
    # Borderline H=h+S^-1/2: the recentered row need not tend to zero in
    # the exp(L*sqrt(S)) weight. Increase L, rather than relying on S alone.
    x, w = np.polynomial.laguerre.laggauss(48)
    kappa = 0.8
    for end in (1e6, 1e9):
        rows = []
        for L in (2., 16., 64.):
            root = np.sqrt(end)
            rs = root-x/L
            s = rs**2
            jac = 2*rs/L
            assert min(s) > end/2
            residual = 1/root
            k1 = -kappa*residual*hyp0f1(2., -kappa*(end-s)*residual)
            k2 = -kappa*end*hyp0f1(2., -kappa*end*(residual-1/rs))*(-0.5/rs**3)
            row = [w @ (jac*abs(k1)), w @ (jac*abs(k2))]
            assert np.all(np.isfinite(row))
            rows.append(row)
        assert min(rows[0]) > 0.35 and max(rows[-1]) < 0.04
        print(f"sqrt-weight late rows S={end:g}, L=2/16/64: {np.round(rows, 5).tolist()}")


def triangle_return():
    # Recover a bottom edge from diagonal data, first marching to the top,
    # then back down with the opposite rectangle orientation.
    kappa = 0.92
    last = None
    for n in (48, 96, 192):
        t = np.linspace(0, 1, n+1)
        z = 2*t+0.4j*np.sin(4*t)
        h = 0.5*np.expm1(3j*t)+0.3*t
        c = kappa*np.outer(np.diff(z), np.diff(h))/4
        coeff = np.array([1+0.4j, -0.7+0.2j, 0.11j])
        bottom = np.polynomial.polynomial.polyval(z, coeff)
        diagonal = sum(a*z**j*hyp0f1(j+1., -kappa*z*h) for j, a in enumerate(coeff))
        V = np.zeros((n+1, n+1), dtype=complex)
        np.fill_diagonal(V, diagonal)
        V[0, :] = bottom[0]
        for i in range(1, n+1):
            for j in range(i+1, n+1):
                q = c[i-1, j-1]
                V[i, j] = (1-q)/(1+q)*(V[i, j-1]+V[i-1, j])-V[i-1, j-1]
        for i in range(1, n+1):
            for j in reversed(range(n)):
                q = c[i-1, j]
                V[i, j] = (1+q)/(1-q)*(V[i, j+1]+V[i-1, j])-V[i-1, j+1]
        error = max(abs(V[:, 0]-bottom))
        print(f"triangle to rectangle: {n} cells/side, recovered bottom error={error:.4e}")
        if last is not None:
            assert 3.8 < last/error < 4.2
        last = error


def angular_growth():
    # Positive series: no large complex quadrature or precision cancellation.
    # A two-sided exponential density has factorial moments.
    k, a, b = 1.6, 0.35, 0.44
    orders = np.arange(37, dtype=float)
    r = 0.62
    for T in (40., 160., 640.):
        # A Poisson density has moments r^n; on z=-iT its edge grows as exp(k*r*T/2).
        poisson_log = k*r*T/2
        # dmu proportional to exp(a*d+b/d) dsigma. On this ray the edge is 0F1.
        smooth_log = np.log(hyp0f1(1., a*(b+k*T/2)))
        print(f"incident T={T:g}: Poisson log/T={poisson_log/T:.5f}, "
              f"entire-density log/sqrt(T)={smooth_log/np.sqrt(T):.5f}")
    points = np.exp(2j*np.pi*np.arange(2048)/2048)
    poisson = (1-r*r)/abs(1-r*points)**2
    meas = np.mean(poisson[None, :]*points[None, :]**orders[:, None], axis=1)
    assert max(abs(meas-r**orders)) < 1e-14 and smooth_log < 1.3*np.sqrt(T)


if __name__ == "__main__":
    dipole_pencil(5, 3, 0.)
    s1, v1 = dipole_pencil(5, 3, 0.085)
    s2, v2 = dipole_pencil(8, 5, 0.085)
    assert abs(s1-s2) < 0.0002 and abs(v1-v2) < 0.002
    fractional_germ()
    critical_rows()
    triangle_return()
    angular_growth()
