"""Exterior Neumann arcs of the hard-ellipse field (floating point, not a certificate).

A rival's protrusion from a hard reference D is bounded by pieces of dD and by
exterior Neumann arcs of the reference field u (common gradient lines of Re u and
Im u).  Conversely, any bounded cell enclosed by such arcs and dD gives a rival
D u cell with the same pattern, if admissible.  So "no protruding hull" is
equivalent to "the exterior Neumann arcs enclose no bounded cell".

Solver: method of fundamental solutions.  u^s = sum_j c_j H_0(k|x - y_j|), with
sources y_j on an inner confocal ellipse, fitted to the Neumann condition by least
squares.  Exponentially convergent for analytic boundaries; validated against the
disk series and by the boundary residual at fresh points.

Scan: on Z_H = {det(grad Re u, grad Im u) = 0}, the quantity
q = |e . grad H|/|grad H| (e the common gradient direction) vanishes along an arc
exactly when that arc is a Neumann arc.  We report the off-symmetry points of Z_H
with small q and test whether they persist under grid refinement.
Run: python3 -I scratchpad/ellipse_neumann_arcs.py
"""
import numpy as np
from scipy.special import hankel1, jv, jvp, h1vp

K = 1.0


class HardEllipse:
    def __init__(self, a, b, alpha, nsrc=None, nbdy=None):
        self.a, self.b = a, b
        self.d = np.array([np.cos(alpha), np.sin(alpha)])
        c = np.sqrt(max(a*a - b*b, 0.0))
        mu0 = np.arccosh(a/c) if c > 0 else None
        nsrc = nsrc or int(40 + 20*K*max(a, b))
        nbdy = nbdy or 3*nsrc
        t = 2*np.pi*np.arange(nsrc)/nsrc
        if c > 0:
            mus = 0.45*mu0 + 0.0*mu0       # confocal source ellipse inside, away from the foci
            self.ys = np.stack([c*np.cosh(mus)*np.cos(t), c*np.sinh(mus)*np.sin(t)])
        else:
            self.ys = np.stack([0.5*a*np.cos(t), 0.5*a*np.sin(t)])
        s = 2*np.pi*(np.arange(nbdy) + 0.5)/nbdy
        xb = np.stack([a*np.cos(s), b*np.sin(s)])
        nb = np.stack([b*np.cos(s), a*np.sin(s)])
        nb /= np.hypot(*nb)
        A = self._dnormal(xb, nb)
        rhs = -1j*K*(nb.T @ self.d)*np.exp(1j*K*(self.d @ xb))
        self.c, *_ = np.linalg.lstsq(A, rhs, rcond=None)

    def _dnormal(self, x, n):
        D1 = x[0][:, None] - self.ys[0][None, :]
        D2 = x[1][:, None] - self.ys[1][None, :]
        r = np.hypot(D1, D2)
        return -K*hankel1(1, K*r)*(n[0][:, None]*D1 + n[1][:, None]*D2)/r

    def residual(self, m=2000):
        s = 2*np.pi*np.arange(m)/m + 0.123
        xb = np.stack([self.a*np.cos(s), self.b*np.sin(s)])
        nb = np.stack([self.b*np.cos(s), self.a*np.sin(s)])
        nb /= np.hypot(*nb)
        du = self._dnormal(xb, nb) @ self.c + 1j*K*(nb.T @ self.d)*np.exp(1j*K*(self.d @ xb))
        return np.abs(du).max()

    def fields(self, X, Y):
        """u, u_x, u_y, and second derivatives at grid points (arrays of same shape)."""
        sh = X.shape
        x, y = X.ravel(), Y.ravel()
        D1 = x[:, None] - self.ys[0][None, :]
        D2 = y[:, None] - self.ys[1][None, :]
        r = np.hypot(D1, D2)
        H0, H1 = hankel1(0, K*r), hankel1(1, K*r)
        # derivatives of H0(kr): d/dx = -k H1 D1/r ; second derivatives via H1' = H0 - H1/(kr)
        g = -K*H1/r
        dgdr = -K*(K*(H0 - H1/(K*r)))/r + K*H1/r**2
        ux = (g*D1) @ self.c
        uy = (g*D2) @ self.c
        uxx = (g + dgdr*D1*D1/r) @ self.c
        uyy = (g + dgdr*D2*D2/r) @ self.c
        uxy = (dgdr*D1*D2/r) @ self.c
        u = H0 @ self.c
        pw = np.exp(1j*K*(self.d[0]*x + self.d[1]*y))
        u = u + pw
        ux = ux + 1j*K*self.d[0]*pw
        uy = uy + 1j*K*self.d[1]*pw
        uxx = uxx - K*K*self.d[0]**2*pw
        uyy = uyy - K*K*self.d[1]**2*pw
        uxy = uxy - K*K*self.d[0]*self.d[1]*pw
        return [v.reshape(sh) for v in (u, ux, uy, uxx, uxy, uyy)]


def disk_check():
    a = 2.0
    E = HardEllipse(a, a, 0.0)
    pts = np.array([[3.0, -4.0], [1.0, 2.5]])
    n = np.arange(60)
    eps = np.where(n == 0, 1, 2)
    r = np.hypot(*pts)
    th = np.arctan2(pts[1], pts[0])
    ex = sum(eps[k]*1j**k*(jv(k, r) - jvp(k, a)/h1vp(k, a)*hankel1(k, r))*np.cos(k*th) for k in n)
    u = E.fields(pts[0], pts[1])[0]
    return np.abs(u - ex).max(), E.residual()


def scan(E, half=None, npts=700, sym_axes=()):
    half = half or max(E.a, E.b) + 18
    xs = np.linspace(-half, half, npts)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    outside = (X/E.a)**2 + (Y/E.b)**2 > 1.04
    u, ux, uy, uxx, uxy, uyy = E.fields(X, Y)
    H = np.imag(np.conj(ux)*uy)
    # grad H analytically: H = Re ux Im uy - Re uy Im ux
    Hx = (uxx.real*uy.imag + ux.real*uxy.imag - uxy.real*ux.imag - uy.real*uxx.imag)
    Hy = (uxy.real*uy.imag + ux.real*uyy.imag - uyy.real*ux.imag - uy.real*uxy.imag)
    gre = np.stack([ux.real, uy.real])
    gim = np.stack([ux.imag, uy.imag])
    e = np.where(np.hypot(*gre) >= np.hypot(*gim), gre, gim)
    e = e/np.maximum(np.hypot(*e), 1e-300)
    gH = np.stack([Hx, Hy])
    q = np.abs((e*gH).sum(0))/np.maximum(np.hypot(*gH), 1e-300)
    sc = np.zeros_like(H, bool)
    sc[:-1] |= np.sign(H[:-1]) != np.sign(H[1:])
    sc[:, :-1] |= np.sign(H[:, :-1]) != np.sign(H[:, 1:])
    sc &= outside
    for ax in sym_axes:     # exclude a band around a symmetry line through the origin
        nrm = np.array([-np.sin(ax), np.cos(ax)])
        sc &= np.abs(nrm[0]*X + nrm[1]*Y) > 3*(xs[1]-xs[0])
    return X[sc], Y[sc], q[sc]


def clusters(x, y, q, thr=1e-2, rad=0.3):
    idx = np.where(q < thr)[0]
    out = []
    for i in idx[np.argsort(q[idx])]:
        if all(np.hypot(x[i]-cx, y[i]-cy) > rad for cx, cy, _, _ in out):
            near = idx[np.hypot(x[idx]-x[i], y[idx]-y[i]) <= rad]
            out.append((x[i], y[i], q[i], len(near)))
    return out


if __name__ == "__main__":
    err, res = disk_check()
    print(f"disk check (a=2): field error {err:.2e}, Neumann residual {res:.2e}")
    cases = []
    for a in (1.0, 2.0, 3.0):
        for ratio in (0.5, 0.8):
            for alpha_deg in (0, 30, 60, 90):
                cases.append((a, ratio*a, np.deg2rad(alpha_deg)))
    print(" a    b    angle | Neumann resid | Z_H pts off-axis | clusters q<1e-2 (coarse -> fine) | largest cluster size (fine)")
    for a, b, al in cases:
        E = HardEllipse(a, b, al)
        sym = []
        if abs(np.sin(al)) < 1e-12:
            sym = [0.0]
        if abs(np.cos(al)) < 1e-12:
            sym = [np.pi/2]
        x1, y1, q1 = scan(E, npts=400, sym_axes=sym)
        x2, y2, q2 = scan(E, npts=800, sym_axes=sym)
        c1, c2 = clusters(x1, y1, q1), clusters(x2, y2, q2)
        big = max([c[3] for c in c2], default=0)
        print(f"{a:3.1f} {b:4.1f} {np.rad2deg(al):5.0f} | {E.residual():.1e} | {len(q2):6d} | "
              f"{len(c1):3d} -> {len(c2):3d} | {big}")
