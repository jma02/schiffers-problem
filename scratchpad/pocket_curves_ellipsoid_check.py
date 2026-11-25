"""Numerical end-to-end check of the triaxial-ellipsoid result (pocket-curves.md, Sec. 1).

Floating point only; a sanity check, not part of the proof.

1. Solve the two-parameter problem: find (r1, r0) such that the ellipsoidal wave
   equation   4 f E'' + 2 f' E' - R E = 0,  f = prod(t + alpha_i),
   R = -k^2 t^2 + r1 t + r0,  has a solution F analytic at all three singular
   points -alpha_i (parity class eps = (0,0,0)). By the proof, F is entire.
2. Locate a zero rho0 > -alpha_3 of F.  The ellipsoid {lambda_1 = rho0} has
   semi-axes sqrt(rho0 + alpha_i).
3. psi(x) = F(lambda_1) F(lambda_2) F(lambda_3), lambda_j(x) the roots of the cubic.
   Check (Delta + k^2) psi = 0 by finite differences at random points inside and
   outside the ellipsoid, next to the focal ellipse and on coordinate planes, and
   check psi = 0 on the ellipsoid.  Also run one odd parity class eps=(1,0,0).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

alpha = np.array([4.0, 2.0, 1.0])


def fpoly(t):
    return np.prod([t + a for a in alpha], axis=0)


def local_solution(a0, Rcoef, eps_here, N=80):
    """Return coefficients c_n with E = s^{nu} sum c_n s^n, nu = eps/2, s = t - a0.
    ODE: 4 f E'' + 2 f' E' - R E = 0.  Write f = s*phi(s)."""
    P = np.poly1d([1.0])
    for a in alpha:
        P = P * np.poly1d([1.0, a0 + a])
    f_s = P.coeffs[::-1]
    fp_s = np.polyder(P).coeffs[::-1]
    Rs = np.poly1d(Rcoef)(np.poly1d([1.0, a0])).coeffs[::-1]
    nu = eps_here / 2.0
    c = np.zeros(N, dtype=complex)
    c[0] = 1.0
    # coefficient of s^{M + nu - 1} in the ODE, for M = 0,1,...
    # 4 f E'':  sum_q f_q c_n (n+nu)(n+nu-1) s^{n+nu-2+q}  -> n = M + 1 - q
    # 2 f' E':  sum_q g_q c_n (n+nu)     s^{n+nu-1+q}      -> n = M - q
    # -R E:     sum_q R_q c_n            s^{n+nu+q}        -> n = M - 1 - q
    for M in range(1, N):
        n_top = M  # from q=1 in f-term and q=0 in g-term
        coef_top = 4 * f_s[1] * (n_top + nu) * (n_top + nu - 1) + 2 * fp_s[0] * (n_top + nu)
        tot = 0.0
        for q in range(2, len(f_s)):
            n = M + 1 - q
            if n >= 0:
                tot += 4 * f_s[q] * c[n] * (n + nu) * (n + nu - 1)
        for q in range(1, len(fp_s)):
            n = M - q
            if n >= 0:
                tot += 2 * fp_s[q] * c[n] * (n + nu)
        for q in range(0, len(Rs)):
            n = M - 1 - q
            if n >= 0:
                tot -= Rs[q] * c[n]
        c[M] = -tot / coef_top
    return c


def eval_local(c, s, nu):
    n = np.arange(len(c))
    v = np.sum(c * s ** n)
    dv = np.sum(c[1:] * n[1:] * s ** (n[1:] - 1))
    sv = np.abs(s) ** nu
    dsv = nu * np.sign(s) * np.abs(s) ** (nu - 1) if nu else 0.0
    return sv * v, dsv * v + sv * dv


def rhs(t, y, Rcoef):
    f = fpoly(t)
    fp = np.polyder(np.poly1d(np.poly(-alpha)))(t)
    R = np.polyval(Rcoef, t)
    return [y[1], (R * y[0] - 2 * fp * y[1]) / (4 * f)]


def integrate(Rcoef, t0, y0, t1):
    sol = solve_ivp(rhs, (t0, t1), y0, args=(Rcoef,), method='DOP853', rtol=1e-12, atol=1e-14)
    return sol.y[:, -1].real


def mismatch(params, k, eps):
    r1, r0 = params
    Rc = [-k ** 2, r1, r0]
    out = []
    # interval (-a1,-a2) and (-a2,-a3)
    for (iL, iR) in [(0, 1), (1, 2)]:
        aL, aR = -alpha[iL], -alpha[iR]
        mid = 0.5 * (aL + aR)
        h = 0.3 * (aR - aL)
        cL = local_solution(aL, Rc, eps[iL]).real
        cR = local_solution(aR, Rc, eps[iR]).real
        yL = eval_local(cL, h, eps[iL] / 2)
        yR = eval_local(cR, -h, eps[iR] / 2)
        yL = integrate(Rc, aL + h, list(yL), mid)
        yR = integrate(Rc, aR - h, list(yR), mid)
        W = yL[0] * yR[1] - yL[1] * yR[0]
        out.append(W / (abs(yL[0]) + abs(yL[1])) / (abs(yR[0]) + abs(yR[1])))
    return out


def solve_params(k_target, eps, guess):
    p = np.array(guess, float)
    for kk in np.linspace(k_target / 30, k_target, 30):
        p = fsolve(mismatch, p, args=(kk, eps), xtol=1e-13)
    return p


def build_F(k, params, eps):
    """Return a function F(t) on [-alpha1, T] (E = prod |t+a_i|^{eps_i/2} F)."""
    Rc = [-k ** 2, params[0], params[1]]
    # E on each interval, normalised to be continuous as an analytic F
    pieces = []
    locs = [local_solution(-a, Rc, e).real for a, e in zip(alpha, eps)]

    def E_local(i, t):
        s = t + alpha[i]
        return eval_local(locs[i], s, eps[i] / 2)[0]

    def Fval_from_E(t, E):
        fac = np.prod([abs(t + a) ** (e / 2) for a, e in zip(alpha, eps)])
        return E / fac

    # F near each singular point = kappa_i * (local series)/(other factors)
    # match kappas at midpoints
    kap = [1.0, None, None]
    for i in (1, 2):
        mid = 0.5 * (-alpha[i - 1] - alpha[i])
        h = 0.3 * (alpha[i - 1] - alpha[i])
        yL = integrate(Rc, -alpha[i - 1] + h, list(eval_local(locs[i - 1], h, eps[i - 1] / 2)), mid)
        yR = integrate(Rc, -alpha[i] - h, list(eval_local(locs[i], -h, eps[i] / 2)), mid)
        # E_left(mid)*kap_{i-1} = E_right(mid)*kap_i * sign; F continuity handles |.| factors
        kap[i] = kap[i - 1] * yL[0] / yR[0]
    return Rc, locs, kap


def F_eval(t, Rc, locs, kap, eps):
    """Evaluate F(t) for real t >= -alpha1 - small, via nearest singular point series or ODE."""
    # choose nearest singular point
    d = np.abs(t + alpha)
    i = int(np.argmin(d))
    gaps = [alpha[0] - alpha[1], alpha[1] - alpha[2]]
    rad = 0.3 * (min(gaps))
    if d[i] <= rad:
        E = kap[i] * eval_local(locs[i], t + alpha[i], eps[i] / 2)[0]
    else:
        # integrate from the closest series point
        s0 = rad if t > -alpha[i] else -rad
        y0 = kap[i] * np.array(eval_local(locs[i], s0, eps[i] / 2))
        E = integrate(Rc, -alpha[i] + s0, list(y0), t)[0]
    fac = np.prod([abs(t + a) ** (e / 2) for a, e in zip(alpha, eps)])
    return E / fac


def lambdas(x):
    # roots of prod(a_i + l) - sum x_i^2 prod_{m != i}(a_m + l)
    p = np.poly1d(np.poly(-alpha))
    for i in range(3):
        others = [alpha[m] for m in range(3) if m != i]
        p = p - x[i] ** 2 * np.poly1d(np.poly(-np.array(others)))
    r = np.sort(np.roots(p.coeffs).real)[::-1]
    return r


def psi(x, Rc, locs, kap, eps, Fcache={}):
    lam = lambdas(x)
    val = np.prod([F_eval(l, Rc, locs, kap, eps) for l in lam])
    return val * np.prod([x[i] ** eps[i] for i in range(3)])


def run(eps, k, guess):
    p = solve_params(k, eps, guess)
    res = mismatch(p, k, eps)
    print(f"eps={eps} k={k}: r1={p[0]:.10f} r0={p[1]:.10f}  residual Wronskians {res[0]:.1e} {res[1]:.1e}")
    Rc, locs, kap = build_F(k, p, eps)
    ts = np.linspace(-alpha[2] + 0.05, 40, 800)
    Fv = np.array([F_eval(t, Rc, locs, kap, eps) for t in ts])
    sgn = np.where(np.diff(np.sign(Fv)) != 0)[0]
    if len(sgn) == 0:
        print("  no zero of F on (-alpha3, 40)")
        return
    from scipy.optimize import brentq
    rho0 = brentq(lambda t: F_eval(t, Rc, locs, kap, eps), ts[sgn[0]], ts[sgn[0] + 1])
    axes = np.sqrt(rho0 + alpha)
    print(f"  first zero rho0={rho0:.6f}; ellipsoid semi-axes {axes.round(5)}")
    rng = np.random.default_rng(1)
    h = 1e-3
    pts = list(rng.uniform(-1.3, 1.3, (6, 3)) * axes)                  # inside/outside
    fe = np.sqrt(alpha[0] - alpha[2]) , np.sqrt(alpha[1] - alpha[2])
    pts += [np.array([fe[0] * np.cos(0.7), fe[1] * np.sin(0.7), 0.0]) * 1.0001]  # focal ellipse
    pts += [np.array([0.3, 0.0, 0.4]), np.array([0.0, 0.0, 0.0]), np.array([2.9, 0.1, -3.2])]
    for x in pts:
        x = np.asarray(x, float)
        v0 = psi(x, Rc, locs, kap, eps)
        lap = 0.0
        for i in range(3):
            e = np.zeros(3); e[i] = h
            lap += (psi(x + e, Rc, locs, kap, eps) - 2 * v0 + psi(x - e, Rc, locs, kap, eps)) / h ** 2
        scale = max(abs(v0), 1e-3) * k ** 2
        print(f"  x={np.round(x,3)}  psi={v0:+.5e}  rel.Helmholtz residual={(lap + k**2 * v0)/scale:+.1e}")
    # vanishing on the ellipsoid
    mx = 0.0
    for th, ph in rng.uniform(0, np.pi, (20, 2)) * [1, 2]:
        x = axes * np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
        mx = max(mx, abs(psi(x, Rc, locs, kap, eps)))
    inner = max(abs(psi(0.5 * axes * u / np.linalg.norm(u), Rc, locs, kap, eps)) for u in rng.normal(size=(10, 3)))
    print(f"  max |psi| on ellipsoid = {mx:.1e}   (typical |psi| inside ~ {inner:.1e})")


if __name__ == "__main__":
    # continuation in k from the k=0 Lame solutions E=1 (R=0) and
    # E=sqrt(t+alpha1) (R = 2t + alpha2 + alpha3)
    run((0, 0, 0), 3.0, [0.0, 0.0])
    run((1, 0, 0), 2.5, [2.0, alpha[1] + alpha[2]])
