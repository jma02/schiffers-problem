"""Explicit threshold for one-wave identification of small 2D soft obstacles.

Proof in soft-small-2d.md.  For a soft obstacle D contained in a disk of radius R
with t = kR, and parameters tau > 0 (Green-function cutoff) and P = k rho
(certificate radius), the bounds below give
    Sigma(t; tau, P) >= sum_n |beta_n| |H_n(P)| >= sup_{|x| >= rho} |u^s|.
If Sigma < 1 and P < j_{1,1}, D is identified among all soft rivals.  Every bound
is increasing in t at fixed (tau, P), so checking t0 covers all 0 < t <= t0.
Run: python3 -I scratchpad/soft_small_2d.py
"""
import numpy as np
from scipy.special import hankel1, jv
from scipy.optimize import minimize

C = 2*np.exp(-np.euler_gamma)          # rho0 = C/k
J11 = 3.8317059702075125


def ell0(T):      # sup |L| for kr <= T  (T <= 0.5)
    return T*T/4*((np.log(C/T) + 1)/(2*np.pi) + 0.25)


def lam1(T):      # sup |dL/dt|, so sup |grad L| = k*lam1
    return T*((np.log(C/T) + 1.5)/(4*np.pi) + 0.125)


def schur(T):     # Schur bound of |Hess L| restricted to a set of area <= pi (T/k)^2, kernel range 2T
    a0 = 1.75/(2*np.pi) + 0.125
    return np.pi*T*T*a0 + T*T/4*(np.log(C/T) + 0.5)


def sigma_total(t, tau, P, nmax=40, verbose=False):
    T = t*np.exp(tau)
    if not (tau > 0 and 2*T <= 0.5 and t < P < J11):
        return np.inf
    Lam = np.log(C/t)                  # lower bound for log(rho0/cap) since cap <= R
    g = 2*np.pi/tau                    # ||grad eta||^2
    l0, l1 = ell0(2*T), lam1(2*T)
    a = l0*np.sqrt(g) + l1*np.sqrt(np.pi)*T
    s0 = np.sqrt(a*a + 2*np.pi*l0*l0/Lam)
    s1 = np.sqrt((np.sqrt(np.pi)*T*l1*np.sqrt(g) + schur(T))**2 + (np.sqrt(np.pi)*T*l1)**2*2*np.pi/Lam)
    theta = np.sqrt((np.sqrt(g)*s0 + s1)**2 + 2*np.pi/Lam*s0*s0)
    if theta >= 1:
        return np.inf
    NI = np.sqrt(g + np.pi*T*T + 2*np.pi/Lam)
    M = NI/(1 - theta)
    # monopole
    Q = 2*np.pi*(1 + s0*M)/np.sqrt(Lam**2 + np.pi**2/4)
    gr0 = np.sqrt(g)*T*T/4 + np.sqrt(np.pi)*T*T/2
    N0 = np.sqrt(gr0**2 + 2*np.pi/Lam*(t*t/4)**2)
    b0 = 0.25*(Q + M*N0)
    tot = b0*abs(hankel1(0, P))
    terms = []
    for n in range(1, nmax+1):
        lf = np.exp(n*np.log(T/2) - np.sum(np.log(np.arange(1, n+1))))
        lfm = np.exp((n-1)*np.log(T/2) - np.sum(np.log(np.arange(1, n))))
        grn = np.sqrt(g)*lf + np.sqrt(np.pi)*T*lfm
        supn = np.exp(n*np.log(t/2) - np.sum(np.log(np.arange(1, n+1))))
        Nn = np.sqrt(grn**2 + 2*np.pi/Lam*supn**2)
        bn = 0.25*M*Nn
        terms.append(2*bn*abs(hankel1(n, P)))
    tot += sum(terms)
    if verbose:
        print(f"  t={t:.4g} tau={tau:.3f} P={P:.3f}: T={T:.4f} Lam={Lam:.3f} theta={theta:.4f} M={M:.4f} "
              f"|Q|<={Q:.4f} monopole term={b0*abs(hankel1(0,P)):.4f} higher={sum(terms):.4f} total={tot:.4f}")
    return tot


def best(t):
    f = lambda v: sigma_total(t, v[0], v[1])
    starts = [(tau, P) for tau in (0.5, 1, 2, 3) for P in (0.5, 1.5, 2.5, 3.5)]
    res = min((minimize(f, s, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-9, maxiter=4000))
               for s in starts), key=lambda r: r.fun)
    return res.fun, res.x


if __name__ == "__main__":
    lo, hi = 1e-6, 0.25
    for _ in range(40):
        mid = np.sqrt(lo*hi)
        if best(mid)[0] < 1:
            lo = mid
        else:
            hi = mid
    val, (tau, P) = best(lo)
    print(f"largest t = kR with Sigma < 1 (float search): t0 ~ {lo:.5g}")
    sigma_total(lo, tau, P, verbose=True)
