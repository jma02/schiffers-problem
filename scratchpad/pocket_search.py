"""Search for an invisible soft pocket: can a soft obstacle's total field vanish on a
closed exterior curve?  (Floating point; a search, not a proof.)

If u_D = 0 on the boundary of a region W disjoint from D, then D and D u W have the
same far field for this one plane wave, a counterexample to one-wave uniqueness.
We minimize the scale-aware residual
    R(D, W) = [int_{dW} |u_D|^2 ds / int_W |u_D|^2 dA] * |W| / |dW|   (dimensionless),
which is about 1 for a field of uniform size and 0 exactly for such a pocket.  Small
fields in a shadow do not make R small, and neither does enlarging W (a first run
without the |W|/|dW| factor drove |W| to 10^7).  Sizes are kept moderate:
0.5 <= mean radius of D <= 4, 18.5 <= |W| <= 80, centre of W within 15 (k = 1).  By Faber-Krahn a pocket needs
|W| >= pi j01^2 (about 18.17).

Solver: Kress's Nystrom method for the combined double/single layer, star-shaped
boundaries, validated against the disk series in `selftest`.
Run: python3 -I scratchpad/pocket_search.py
"""
import numpy as np
from scipy.special import hankel1, jv, jvp, h1vp
from scipy.optimize import minimize

EULER = 0.5772156649015329
K = 1.0


def star(params, n2, center=(0.0, 0.0)):
    """Star curve radius = exp(log-Fourier); params = [log a0, c1, s1, c2, s2, ...]."""
    t = np.pi*np.arange(n2)/(n2//2)
    m = (len(params)-1)//2
    lr = params[0] + sum(params[2*j-1]*np.cos(j*t) + params[2*j]*np.sin(j*t) for j in range(1, m+1))
    dlr = sum(-j*params[2*j-1]*np.sin(j*t) + j*params[2*j]*np.cos(j*t) for j in range(1, m+1))
    ddlr = sum(-j*j*params[2*j-1]*np.cos(j*t) - j*j*params[2*j]*np.sin(j*t) for j in range(1, m+1))
    r = np.exp(lr)
    dr = r*dlr
    ddr = r*(ddlr + dlr**2)
    c, s = np.cos(t), np.sin(t)
    x = np.stack([center[0] + r*c, center[1] + r*s])
    dx = np.stack([dr*c - r*s, dr*s + r*c])
    ddx = np.stack([ddr*c - 2*dr*s - r*c, ddr*s + 2*dr*c - r*s])
    return t, x, dx, ddx


from functools import lru_cache


@lru_cache(maxsize=None)
def kress_weights(n2):
    n = n2//2
    t = np.pi*np.arange(n2)/n
    d = t[:, None] - t[None, :]
    m = np.arange(1, n)
    R = -(2*np.pi/n)*np.sum(np.cos(m[None, None, :]*d[..., None])/m, axis=-1) - (np.pi/n**2)*np.cos(n*d)
    return R


class Soft:
    def __init__(self, params, d=(1.0, 0.0), n2=128, eta=None):
        self.n2 = n2
        t, x, dx, ddx = star(params, n2)
        self.x, self.dx = x, dx
        self.sp = np.hypot(*dx)
        eta = K if eta is None else eta
        n = n2//2
        X1 = x[0][:, None] - x[0][None, :]
        X2 = x[1][:, None] - x[1][None, :]
        r = np.hypot(X1, X2)
        np.fill_diagonal(r, 1.0)
        nd = dx[1][None, :]*(-X1) - dx[0][None, :]*(-X2)      # x2'(tau)(x1(tau)-x1(t)) - x1'(tau)(x2(tau)-x2(t))
        H0, H1 = hankel1(0, K*r), hankel1(1, K*r)
        J0, J1 = jv(0, K*r), jv(1, K*r)
        L = 0.5j*K*nd*H1/r
        L1 = (K/(2*np.pi))*(-nd)*J1/r
        M = 0.5j*H0*self.sp[None, :]
        M1 = -(1/(2*np.pi))*J0*self.sp[None, :]
        tt = np.pi*np.arange(n2)/n
        lg = np.log(4*np.sin((tt[:, None]-tt[None, :])/2)**2 + np.eye(n2))
        L2 = L - L1*lg
        M2 = M - M1*lg
        diagL2 = (dx[0]*ddx[1] - dx[1]*ddx[0])/(2*np.pi*self.sp**2)
        diagM2 = (0.5j - EULER/np.pi - np.log(K*self.sp/2)/np.pi)*self.sp
        np.fill_diagonal(L1, 0.0)
        np.fill_diagonal(L2, diagL2)
        np.fill_diagonal(M1, -self.sp/(2*np.pi))
        np.fill_diagonal(M2, diagM2)
        Rw = kress_weights(n2)
        A = np.eye(n2) - (Rw*(L1 + 1j*eta*M1) + (np.pi/n)*(L2 + 1j*eta*M2))
        self.d = np.array(d)
        ui = np.exp(1j*K*(self.d @ x))
        self.phi = np.linalg.solve(A, -2*ui)
        self.eta = eta
        self.w = np.pi/n

    def total(self, pts):
        """Total field at points pts (2, m), away from the boundary."""
        Y = self.x
        D1 = pts[0][:, None] - Y[0][None, :]
        D2 = pts[1][:, None] - Y[1][None, :]
        r = np.hypot(D1, D2)
        nu = np.stack([self.dx[1], -self.dx[0]])          # outward normal times |x'|
        dPhi = 0.25j*K*hankel1(1, K*r)*(nu[0][None, :]*D1 + nu[1][None, :]*D2)/r
        Phi = 0.25j*hankel1(0, K*r)*self.sp[None, :]
        us = (dPhi - 1j*self.eta*Phi) @ self.phi * self.w
        return np.exp(1j*K*(self.d @ pts)) + us


def disk_exact(a, pts, d=(1.0, 0.0), N=60):
    r = np.hypot(*pts)
    th = np.arctan2(pts[1], pts[0]) - np.arctan2(d[1], d[0])
    n = np.arange(N+1)
    eps = np.where(n == 0, 1, 2)
    coef = eps*1j**n
    out = np.zeros(r.shape, complex)
    for k_, c in zip(n, coef):
        out += c*(jv(k_, K*r) - jv(k_, K*a)/hankel1(k_, K*a)*hankel1(k_, K*r))*np.cos(k_*th)
    return out


def selftest():
    a = 2.0
    pts = np.array([[3.0, -4.0, 0.5, 6.0], [1.0, 2.0, -3.5, 0.0]])
    for n2 in (64, 128):
        S = Soft([np.log(a)], n2=n2)
        err = np.abs(S.total(pts) - disk_exact(a, pts)).max()
        print(f"  disk a=2, n2={n2}: max error {err:.2e}")
    return err


GL_X, GL_W = np.polynomial.legendre.leggauss(10)


def residual(S, wparams, center, ns=64):
    t, x, dx, _ = star(wparams, ns, center)
    sp = np.hypot(*dx)
    ub = S.total(x)
    num = np.sum(np.abs(ub)**2*sp)*(2*np.pi/ns)
    # interior: polar about center, radius rho(t)
    rho = np.hypot(x[0]-center[0], x[1]-center[1])
    s = (GL_X + 1)/2
    pts_r = rho[None, :]*s[:, None]
    P = np.stack([center[0] + pts_r*np.cos(t)[None, :], center[1] + pts_r*np.sin(t)[None, :]])
    ui = S.total(P.reshape(2, -1)).reshape(pts_r.shape)
    den = np.sum((GL_W/2)[:, None]*np.abs(ui)**2*pts_r*rho[None, :])*(2*np.pi/ns)
    area = 0.5*np.sum(rho**2)*(2*np.pi/ns)
    perim = np.sum(sp)*(2*np.pi/ns)
    # dimensionless: about 1 for a field of uniform size, 0 only for an exact pocket
    return num/den*area/perim, area, x


def objective(v, mD, mW, dmin=1.0, amin=18.5, amax=80.0):
    pD = v[:2*mD+1]
    c = v[2*mD+1:2*mD+3]
    pW = v[2*mD+3:]
    S = Soft(pD, n2=128)
    R, area, xw = residual(S, pW, c)
    # penalties: W away from D (distance of W boundary from D boundary), Faber-Krahn area
    dist = np.min(np.hypot(xw[0][:, None]-S.x[0][None, :], xw[1][:, None]-S.x[1][None, :]))
    pen = 50*max(0, dmin-dist)**2 + 0.05*max(0, amin-area)**2 + 0.05*max(0, area-amax)**2
    aD = np.exp(v[0])
    pen += 10*max(0, aD-4.0)**2 + 10*max(0, 0.5-aD)**2
    cd = np.hypot(*c)
    pen += 10*max(0, cd-15.0)**2
    # keep shapes tame
    pen += 0.5*np.sum(np.asarray(v[1:2*mD+1])**2 > 0.25) + 0.5*np.sum(np.asarray(pW[1:])**2 > 0.25)
    return R + pen


def trial(seed, mD=4, mW=4, maxfev=2500):
    rng = np.random.default_rng(seed)
    aD = rng.uniform(0.6, 2.5)
    pD = np.concatenate([[np.log(aD)], 0.08*rng.standard_normal(2*mD)])
    ang = rng.uniform(0, 2*np.pi)
    rW = rng.uniform(2.5, 3.5)
    dist = aD + rW + rng.uniform(1.5, 4)
    c = dist*np.array([np.cos(ang), np.sin(ang)])
    pW = np.concatenate([[np.log(rW)], 0.08*rng.standard_normal(2*mW)])
    v0 = np.concatenate([pD, c, pW])
    r0 = objective(v0, mD, mW)
    res = minimize(objective, v0, args=(mD, mW), method="Nelder-Mead",
                   options=dict(maxiter=maxfev, maxfev=maxfev, xatol=1e-6, fatol=1e-9, adaptive=True))
    v = res.x
    S = Soft(v[:2*mD+1], n2=128)
    R, area, _ = residual(S, v[2*mD+3:], v[2*mD+1:2*mD+3])
    return seed, r0, res.fun, R, area, float(np.exp(v[0])), float(np.hypot(*v[2*mD+1:2*mD+3])), v.tolist()


if __name__ == "__main__":
    import sys, json
    from multiprocessing import Pool
    print("self-test against the disk series:")
    selftest()
    seeds = range(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
    with Pool(8) as pool:
        out = pool.map(trial, seeds)
    for seed, r0, f, R, area, aD, cd, v in sorted(out, key=lambda o: o[3]):
        print(f"seed {seed:2d}: R {r0:.4f} -> {f:.5f} (pure R {R:.5f}); |W|={area:.2f}, "
              f"D mean radius {aD:.2f}, W centre distance {cd:.2f}")
    json.dump(out, open("pocket_search_out.json", "w"))
