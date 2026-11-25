"""Finite pointwise criterion excluding protruding hulls, checked for hard ellipses.

See neumann-arcs.md, section 5.  For a planar hard reference with analytic
boundary and one wave, no rival protrudes provided:
 (S1) d_s u != 0 on dD.  (Symmetric incidence: d_s u vanishes exactly at the two
      axis points; then we require grad u != 0 along the exterior axis rays.)
 (S2) at every critical point p of Re u in the enclosure ball, outside D:
      grad Im u(p) != 0 and tau(p) = n^T Hess(Re u)(p) t != 0, where
      t = grad Im u / |grad Im u| and n is perpendicular to t.
Floating point; the field comes from the validated MFS solver in
ellipse_neumann_arcs.py.
Run: python3 -I scratchpad/ellipse_criterion.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ellipse_neumann_arcs import HardEllipse, K  # noqa: E402


def enclosure_radius(E):
    """2D tilted-supporting-line enclosure (hard-support.md section 1): if
    |grad u^s| <= k delta on |x| >= R, all rivals lie in the ball of radius
    R/sqrt(1 - delta^2).  We sample the circle and assume the decay continues
    beyond it (floating-point heuristic)."""
    th = np.linspace(0, 2*np.pi, 721)
    best = None
    for R in np.arange(max(E.a, E.b) + 1.0, max(E.a, E.b) + 40.0, 0.5):
        X, Y = R*np.cos(th), R*np.sin(th)
        _, ux, uy, *_ = E.fields(X, Y)
        pw = np.exp(1j*K*(E.d[0]*X + E.d[1]*Y))
        gsx, gsy = ux - 1j*K*E.d[0]*pw, uy - 1j*K*E.d[1]*pw
        delta = np.sqrt(np.abs(gsx)**2 + np.abs(gsy)**2).max()/K
        if delta < 0.6:
            R0 = R/np.sqrt(1 - delta**2)
            if best is None or R0 < best:
                best = R0
            if delta < 0.3:
                break
    return best


def critical_points(E, R0, h=0.05, chunk=200000):
    xs = np.arange(-R0, R0 + h, h)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    gx = np.empty(X.shape)
    gy = np.empty(X.shape)
    fx, fy, gfx, gfy = X.ravel(), Y.ravel(), gx.ravel(), gy.ravel()
    for i0 in range(0, fx.size, chunk):
        _, ux, uy, *_ = E.fields(fx[i0:i0+chunk], fy[i0:i0+chunk])
        gfx[i0:i0+chunk], gfy[i0:i0+chunk] = ux.real, uy.real
    keep = ((X/E.a)**2 + (Y/E.b)**2 > 1.0) & (X**2 + Y**2 < R0**2)
    def changes(g):
        q = np.stack([g[:-1, :-1], g[1:, :-1], g[:-1, 1:], g[1:, 1:]])
        return (q.min(0) < 0) & (q.max(0) > 0)
    cell = changes(gx) & changes(gy) & keep[:-1, :-1]
    seeds = np.stack([X[:-1, :-1][cell] + h/2, Y[:-1, :-1][cell] + h/2], axis=1)
    pts = []
    for x0, y0 in seeds:
        p = np.array([x0, y0])
        for _ in range(30):
            _, ux, uy, uxx, uxy, uyy = E.fields(np.array([p[0]]), np.array([p[1]]))
            g = np.array([ux.real[0], uy.real[0]])
            Hm = np.array([[uxx.real[0], uxy.real[0]], [uxy.real[0], uyy.real[0]]])
            step = np.linalg.solve(Hm, g)
            p = p - step
            if np.hypot(*step) < 1e-13:
                break
        # boundary critical points (d_s Re u = 0 on dD) have tau = 0 automatically and are covered by (S1)
        if (p[0]/E.a)**2 + (p[1]/E.b)**2 <= 1.001 or np.hypot(*p) > R0:
            continue
        if all(np.hypot(*(p - q)) > 1e-6 for q in pts):
            pts.append(p)
    return pts


def s2_values(E, pts):
    out = []
    for p in pts:
        _, ux, uy, uxx, uxy, uyy = E.fields(np.array([p[0]]), np.array([p[1]]))
        gim = np.array([ux.imag[0], uy.imag[0]])
        gre = np.array([ux.real[0], uy.real[0]])
        Hm = np.array([[uxx.real[0], uxy.real[0]], [uxy.real[0], uyy.real[0]]])
        t = gim/np.hypot(*gim)
        n = np.array([-t[1], t[0]])
        tau = n @ Hm @ t / max(np.abs(Hm).max(), 1e-300)
        out.append((np.hypot(*gim), abs(tau), np.hypot(*gre)))
    return out


def s1_value(E, alpha):
    s = np.linspace(0, 2*np.pi, 4000, endpoint=False)
    X, Y = E.a*np.cos(s), E.b*np.sin(s)
    _, ux, uy, *_ = E.fields(X, Y)
    tx, ty = -E.a*np.sin(s), E.b*np.cos(s)
    nrm = np.hypot(tx, ty)
    ds = (ux*tx + uy*ty)/nrm
    sym = abs(np.sin(alpha)) < 1e-12 or abs(np.cos(alpha)) < 1e-12
    if not sym:
        return "min |d_s u| on dD", np.abs(ds).min()
    # symmetric: grad u along the exterior axis rays (axis = direction of incidence)
    axis = np.array([np.cos(alpha), np.sin(alpha)])
    half = np.hypot(E.a*axis[0], E.b*axis[1])
    r = np.linspace(half*1.0005, half + 60, 6000)
    vals = []
    for sgn in (1, -1):
        X, Y = sgn*r*axis[0], sgn*r*axis[1]
        _, ux, uy, *_ = E.fields(X, Y)
        vals.append(np.sqrt(np.abs(ux)**2 + np.abs(uy)**2).min())
    return "min |grad u| on axis rays", min(vals)


if __name__ == "__main__":
    print(" a    b   angle |  R0   | #crit(Re u) | min|grad Im u| at crit | min|tau| | (S1) quantity | verdict")
    for a in (1.0, 2.0, 3.0):
        for ratio in (0.5, 0.8):
            for adeg in (0, 30, 60, 90):
                al = np.deg2rad(adeg)
                E = HardEllipse(a, ratio*a, al)
                R0 = enclosure_radius(E)
                pts = critical_points(E, R0)
                if abs(np.sin(al)) < 1e-12 or abs(np.cos(al)) < 1e-12:
                    # symmetric incidence: critical points on the axis have tau = 0 by
                    # symmetry; the Neumann arc there is the axis itself, which (S1')
                    # sends to infinity, so only off-axis points need (S2)
                    nax = np.array([-np.sin(al), np.cos(al)])
                    pts = [p for p in pts if abs(nax @ p) > 1e-8]
                vals = s2_values(E, pts)
                mg = min(v[0] for v in vals) if vals else np.inf
                mt = min(v[1] for v in vals) if vals else np.inf
                lab, s1 = s1_value(E, al)
                ok = s1 > 1e-6 and mg > 1e-6 and mt > 1e-6
                print(f"{a:3.1f} {ratio*a:4.1f} {adeg:4d} | {R0:5.1f} | {len(pts):5d} | {mg:.3e} | {mt:.3e} | "
                      f"{lab} {s1:.3e} | {'excluded' if ok else 'INCONCLUSIVE'}")


def symmetric_junction_check(E, alpha):
    """Symmetric incidence: (i) d_s u vanishes on dD only at the two axis points;
    (ii) at each axis point the leading term of H is (a1 b2 - a2 b1) v1 v2, with
    A = Hess Re u, B = Hess Im u diagonal in the (axis, tangent) frame.  A nonzero
    coefficient means the zero set of H there is exactly the axis and dD, so the
    axis ray is the only exterior Neumann arc leaving dD."""
    s = np.linspace(0, 2*np.pi, 8000, endpoint=False)
    X, Y = E.a*np.cos(s), E.b*np.sin(s)
    _, ux, uy, *_ = E.fields(X, Y)
    tx, ty = -E.a*np.sin(s), E.b*np.cos(s)
    ds = np.abs((ux*tx + uy*ty)/np.hypot(tx, ty))
    axis = np.array([np.cos(alpha), np.sin(alpha)])
    half = np.hypot(E.a*axis[0], E.b*axis[1])
    pax = [half*axis, -half*axis]
    far = np.ones_like(s, bool)
    for p in pax:
        far &= np.hypot(X - p[0], Y - p[1]) > 0.05*half
    coeffs = []
    for p in pax:
        _, ux, uy, uxx, uxy, uyy = E.fields(np.array([p[0]]), np.array([p[1]]))
        e1, e2 = axis, np.array([-axis[1], axis[0]])
        A = np.array([[uxx.real[0], uxy.real[0]], [uxy.real[0], uyy.real[0]]])
        B = np.array([[uxx.imag[0], uxy.imag[0]], [uxy.imag[0], uyy.imag[0]]])
        a1, a2 = e1 @ A @ e1, e2 @ A @ e2
        b1, b2 = e1 @ B @ e1, e2 @ B @ e2
        off = max(abs(e1 @ A @ e2), abs(e1 @ B @ e2))
        coeffs.append((abs(a1*b2 - a2*b1)/max(np.abs(A).max()*np.abs(B).max(), 1e-300), off))
    return ds[far].min(), coeffs


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "junctions":
    pass
