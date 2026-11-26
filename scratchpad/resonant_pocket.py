"""Approximate invisible pockets for a lossless potential q >= 0 (radial, exact modes).

q = mu > k^2 on a < r < b (an evanescent barrier ring), q = 0 elsewhere, k = 1.
Mode by mode (exact Bessel / modified Bessel matching), the field inside r < a is
    u = sum_n eps_n i^n A_n J_n(r) cos(n theta).
Tuning a to the cavity resonance of the n = 0 mode (near the second zero j_{0,2})
makes A_0 dominate, so u is close to a multiple of J_0(r) inside the cavity, which
vanishes on the circle r = j_{0,1}.  The pocket residual
    R = [int_{dW} |u|^2 / int_W |u|^2] |W|/|dW|,   W = {r < j_{0,1}}
is about 1 for a generic field and 0 for an exact pocket.  An exact pocket is
impossible here: radial q keeps every mode (A_n != 0), and no two J_n share a
positive zero (Bourget).  This only shows that the residual can be made arbitrarily
small with bounded q >= 0.
Run: python3 -I scratchpad/resonant_pocket.py
"""
import numpy as np
from scipy.special import jv, jvp, hankel1, h1vp, iv, ivp, kv, kvp, jn_zeros
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

J01, J02 = jn_zeros(0, 2)
NMAX = 40


def inner_coeffs(a, b, mu):
    kap = np.sqrt(mu - 1.0)
    A = np.zeros(NMAX + 1, complex)
    for n in range(NMAX + 1):
        # unknowns A (inner), B, C (barrier), S (scattered); incident J_n with unit coefficient
        M = np.array([
            [jv(n, a), -iv(n, kap*a), -kv(n, kap*a), 0],
            [jvp(n, a), -kap*ivp(n, kap*a), -kap*kvp(n, kap*a), 0],
            [0, iv(n, kap*b), kv(n, kap*b), -hankel1(n, b)],
            [0, kap*ivp(n, kap*b), kap*kvp(n, kap*b), -h1vp(n, b)],
        ], complex)
        rhs = np.array([0, 0, jv(n, b), jvp(n, b)], complex)
        A[n] = np.linalg.solve(M, rhs)[0]
    return A


def residual(a, b, mu, r0=J01):
    A = inner_coeffs(a, b, mu)
    n = np.arange(NMAX + 1)
    w = np.where(n == 0, 1.0, 0.5) * np.where(n == 0, 1.0, 4.0)   # eps_n^2 * <cos^2>
    c2 = np.abs(A)**2 * w
    num = 2*np.pi*r0*np.sum(c2*jv(n, r0)**2)
    den = 2*np.pi*np.sum([c2[k]*quad(lambda r: jv(k, r)**2*r, 0, r0)[0] for k in range(NMAX + 1)])
    return num/den*(r0/2), np.abs(A[0]), np.abs(A[1:]).max()


if __name__ == "__main__":
    mu = 4.0
    print(f"barrier q = {mu} (> k^2 = 1) on a < r < a + L;  pocket W = disk of radius j01 = {J01:.4f}")
    n = np.arange(NMAX + 1)
    w = np.where(n == 0, 1.0, 2.0)
    num = J01*np.sum(w*jv(n, J01)**2)
    den = np.sum([w[k]*quad(lambda r: jv(k, r)**2*r, 0, J01)[0] for k in range(NMAX + 1)])
    print(f"plane wave alone (no barrier): R = {num/den*J01/2:.3f}")
    for L in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        f = lambda a: -inner_coeffs(a, a + L, mu)[0].__abs__()
        grid = np.linspace(4.0, 7.0, 601)
        vals = [f(x) for x in grid]
        i = int(np.argmin(vals))
        res = minimize_scalar(f, bounds=(grid[max(i-1, 0)], grid[min(i+1, 600)]), method="bounded",
                              options=dict(xatol=1e-13))
        a = res.x
        R, A0, Arest = residual(a, a + L, mu)
        print(f"L = {L:3.1f}: resonant a = {a:.10f}   |A_0| = {A0:10.3e}   max_n>0 |A_n| = {Arest:8.3e}   R = {R:.3e}")
