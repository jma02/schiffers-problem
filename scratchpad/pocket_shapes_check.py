"""Sanity check for pocket-shapes.md, Theorem 2 (spheroids).

For prolate and oblate spheroidal coordinates with focal half-distance f and
c = k f, compute an angular spheroidal function S_mn(eta) = (1-eta^2)^{m/2} F(eta)
(Legendre-Galerkin), then evaluate the separated product

    prolate:  U(x) = (x1 + i x2)^m F(xi) F(eta)
    oblate :  U(x) = (x1 + i x2)^m F(i xi) F(eta)

at Cartesian points and check (Delta + k^2) U = 0 by finite differences at
points inside, outside, on the focal segment / focal circle and near the axis.
This tests the claim that the product is an ENTIRE Helmholtz solution (it is
smooth across every coordinate singularity). Then locate xi0 with F(xi0)=0
(resp. F(i xi0)=0) and check that U vanishes on the spheroid xi = xi0, i.e.
that U restricted to the spheroid is a genuine Dirichlet eigenfunction that
extends to all of R^3.

Floating point only; this is a check, not a proof.
"""
import numpy as np
from numpy.polynomial import legendre as L
from math import factorial, sqrt
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

k = 1.0
f = 2.0
c = k * f


def angular(m, n_index, oblate, R=40):
    ls = np.arange(m, m + R + 2)
    a = np.array([sqrt((l * l - m * m) / (4.0 * l * l - 1.0)) if l > m else 0.0 for l in ls])
    N = len(ls)
    J = np.zeros((N, N))
    for i in range(N - 1):
        J[i, i + 1] = J[i + 1, i] = a[i + 1]
    J2 = (J @ J)[:R, :R]
    sgn = -1.0 if oblate else 1.0
    A = np.diag(ls[:R] * (ls[:R] + 1.0)) + sgn * c * c * J2
    w, v = np.linalg.eigh(A)
    d = v[:, n_index]
    lam = w[n_index]
    # F(t) = sum d_r Nl P_l^{(m)}(t)  (common sign (-1)^m dropped)
    coef = np.zeros(m + R + 1)
    for r in range(R):
        l = m + r
        Nl = sqrt((2 * l + 1) / 2.0 * factorial(l - m) / factorial(l + m))
        e = np.zeros(l + 1)
        e[l] = 1.0
        der = L.legder(e, m) if m > 0 else e
        coef[: len(der)] += d[r] * Nl * der
    return lam, coef


_CACHE = {}


def _ode_params(coef):
    return _CACHE[id(coef)]


def register(coef, m, lam, oblate):
    _CACHE[id(coef)] = (m, lam, oblate)


def F_series(coef, t):
    return L.legval(t, coef)


def F(coef, t):
    """Entire function F. Legendre series for |t|<=1.05; for larger |t|
    integrate the ODE (1-t^2)Y'' - 2(m+1) t Y' + (lam - m(m+1) - s c^2 t^2) Y = 0
    (s=+1 prolate, -1 oblate) from t=0 along a polygon avoiding t=+-1."""
    t = complex(t)
    if abs(t.imag) < 1e-14 and abs(t.real) <= 1.05:
        return complex(F_series(coef, t))
    m, lam, oblate = _ode_params(coef)
    s = -1.0 if oblate else 1.0
    y0 = complex(F_series(coef, 0.0))
    dy0 = complex(L.legval(0.0, L.legder(coef)))
    # polygon 0 -> i*1 -> Re(t)+i*(1 if Im t>=0 else ...) -> t ; keeps away from +-1
    hgt = 1.0 if t.imag >= 0 else -1.0
    verts = [0j, 1j * hgt, t.real + 1j * hgt, t]
    y = np.array([y0, dy0])
    for a, b in zip(verts[:-1], verts[1:]):
        if abs(b - a) < 1e-15:
            continue
        def rhs(tau, Y, a=a, b=b):
            z = a + (b - a) * tau
            yy, dy = Y
            d2 = -(-2 * (m + 1) * z * dy + (lam - m * (m + 1) - s * c * c * z * z) * yy) / (1 - z * z)
            return np.array([dy * (b - a), d2 * (b - a)])
        sol = solve_ivp(rhs, (0.0, 1.0), y, rtol=1e-12, atol=1e-14, method="DOP853")
        y = sol.y[:, -1]
    return y[0]


def U_prolate(coef, m, x):
    x1, x2, x3 = x
    r1 = np.sqrt(x1**2 + x2**2 + (x3 - f) ** 2)
    r2 = np.sqrt(x1**2 + x2**2 + (x3 + f) ** 2)
    xi = (r1 + r2) / (2 * f)
    eta = (r2 - r1) / (2 * f)
    return (x1 + 1j * x2) ** m * F(coef, xi) * F(coef, eta)


def U_oblate(coef, m, x):
    x1, x2, x3 = x
    A = (x1**2 + x2**2 + x3**2) / f**2 - 1.0
    B = x3 / f
    disc = np.sqrt(A * A + 4 * B * B)
    # stable root of xi^2 - eta^2 = A, xi*eta = B (avoid cancellation when A<0)
    xi2 = (A + disc) / 2.0 if A >= 0 else (2 * B * B / (disc - A) if disc - A > 0 else 0.0)
    xi = np.sqrt(xi2)
    if xi > 1e-12:
        eta = B / xi
    else:
        eta = np.sqrt(max(-A, 0.0))
    return (x1 + 1j * x2) ** m * F(coef, 1j * xi) * F(coef, eta)


def helm_residual(Ufun, x, h=1e-3):
    x = np.asarray(x, float)
    u0 = Ufun(x)
    lap = 0.0
    for i in range(3):
        e = np.zeros(3)
        e[i] = h
        lap += Ufun(x + e) - 2 * u0 + Ufun(x - e)
    lap /= h * h
    scale = max(abs(u0), 1e-300)
    # also normalise by a local magnitude to avoid false alarms near nodes
    loc = max([abs(u0)] + [abs(Ufun(x + 0.2 * e)) for e in np.eye(3)] + [1e-300])
    return abs(lap + k * k * u0) / loc


def main():
    rng = np.random.default_rng(0)
    special_prolate = [
        (1e-4, 0.0, 0.3 * f), (0.0, 1e-4, -0.9 * f),  # focal segment
        (2e-4, 1e-4, 1.5 * f), (0.0, 0.0, 1.0 * f + 1e-4),  # axis beyond focus
        (2.5, -1.0, 3.0), (-4.0, 3.0, -2.0),  # far outside
    ]
    special_oblate = [
        (f * 0.7071, f * 0.7071, 1e-4), (f + 1e-4, 0.0, 0.0),  # near focal circle
        (0.3, 0.2, 1e-4),  # focal disk
        (1e-4, 0.0, 1.7), (2e-4, 1e-4, -0.4),  # axis
        (4.0, 1.0, -3.0),
    ]
    for oblate in (False, True):
        name = "oblate" if oblate else "prolate"
        for m, nidx in [(0, 0), (0, 1), (1, 0), (2, 1), (3, 2)]:
            lam, coef = angular(m, nidx, oblate)
            register(coef, m, lam, oblate)
            Uf = (lambda x, coef=coef, m=m: U_oblate(coef, m, x)) if oblate else \
                 (lambda x, coef=coef, m=m: U_prolate(coef, m, x))
            pts = list(special_oblate if oblate else special_prolate)
            pts += [tuple(rng.uniform(-4, 4, 3)) for _ in range(20)]
            res = max(helm_residual(Uf, p) for p in pts)
            # Dirichlet root of the radial factor
            if oblate:
                g = lambda s: F(coef, 1j * s).real if (nidx % 2 == 0) else F(coef, 1j * s).imag
                grid = np.linspace(1e-3, 6.0, 240)
            else:
                g = lambda s: F(coef, s).real
                grid = np.linspace(1.0 + 1e-6, 6.0, 240)
            vals = np.array([g(s) for s in grid])
            idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
            msg = "no radial zero in range"
            if len(idx):
                xi0 = brentq(g, grid[idx[0]], grid[idx[0] + 1])
                # sample points on spheroid xi = xi0
                bmax = 0.0
                umax = 0.0
                for _ in range(30):
                    eta = rng.uniform(-1, 1)
                    ph = rng.uniform(0, 2 * np.pi)
                    if oblate:
                        rho = f * np.sqrt((xi0**2 + 1) * (1 - eta**2))
                    else:
                        rho = f * np.sqrt((xi0**2 - 1) * (1 - eta**2))
                    x = np.array([rho * np.cos(ph), rho * np.sin(ph), f * xi0 * eta])
                    bmax = max(bmax, abs(Uf(x)))
                    umax = max(umax, abs(Uf(0.5 * x)), abs(Uf(2.0 * x)))
                msg = f"xi0={xi0:.6f}  max|U| on spheroid / max|U| nearby = {bmax / umax:.2e}"
            print(f"{name:8s} m={m} n-index={nidx} lambda={lam:9.5f}  max rel Helmholtz residual={res:.2e}  {msg}")


if __name__ == "__main__":
    main()
