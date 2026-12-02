"""Independent NumPy/SciPy checks of the soft-disk certificate machinery.

Not part of the proof.  Checks:
  1. interval Bessel / sin / log enclosures contain SciPy/NumPy values;
  2. centre enclosures of u, u_r, u_theta, U_z (soft_disk_cert.eval_boxes)
     contain independent SciPy values (U_z with b_n' from the quotient rule);
  3. the second-derivative bounds M_ij dominate finite-difference second
     derivatives at random points of random boxes;
  4. the far-field bound dominates sampled |u^s| on r >= R0;
  5. negative control: the value test never passes on a box that touches
     the wall (where u = 0);
  6. the small-z lemma of soft-disk-2d.md: its two inequalities, and the
     true quantities they bound, for z in [1e-8, 0.01].
Run: python3 -I scratchpad/soft_disk_cert_check.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.special import jv, yv, hankel1, jvp, h1vp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_disk_cert as C                      # noqa: E402
from soft_disk_cert_ia import Cx, Iv, sincos, ln, bessel_all  # noqa: E402

rng = np.random.default_rng(1)
NS = 30


def field(z, r, t):
    """u(r,theta;z) via SciPy, broadcasting r,t,z of equal shape."""
    u = np.exp(1j * r * np.cos(t))
    for n in range(NS + 1):
        e = 1.0 if n == 0 else 2.0
        u = u - e * 1j ** n * jv(n, z) / hankel1(n, z) * hankel1(n, r) * np.cos(n * t)
    return u


def U(z, s, t):
    return field(z, z + s, t)


def derivs(z, s, t):
    """Analytic u_r, u_theta and U_z = u_r + d_z u|_r via SciPy (b_n' by the quotient rule)."""
    r = z + s
    e0 = np.exp(1j * r * np.cos(t))
    ur, ut, uz = 1j * np.cos(t) * e0, -1j * r * np.sin(t) * e0, 0
    for n in range(NS + 1):
        e = (1.0 if n == 0 else 2.0) * 1j ** n
        Hz, Hr = hankel1(n, z), hankel1(n, r)
        b = jv(n, z) / Hz
        bp = (jvp(n, z) * Hz - jv(n, z) * h1vp(n, z)) / Hz ** 2
        ur = ur - e * b * h1vp(n, r) * np.cos(n * t)
        ut = ut + e * b * n * Hr * np.sin(n * t)
        uz = uz - e * bp * Hr * np.cos(n * t)
    return ur, ut, ur + uz


def check1():
    assert Cx(Iv(-1, 1), Iv(-2, 0)).abslo() == 0
    assert 0 < Cx(Iv(3, 4), Iv(4, 6)).abslo() <= 5
    x = np.concatenate([np.geomspace(0.003, 11.99, 600), np.linspace(12, 80, 600)])
    X = Iv(x)
    J, Y = bessel_all(X, 20)
    n = np.arange(21)[:, None]
    js, ys = jv(n, x), yv(n, x)
    H = np.hypot(js, ys)
    okJ = (J.lo - 1e-13 * H <= js) & (js <= J.hi + 1e-13 * H)
    okY = (Y.lo - 1e-13 * np.abs(ys) <= ys) & (ys <= Y.hi + 1e-13 * np.abs(ys))
    s, c = sincos(X * 2.3)
    L = ln(X)
    print(f"1. Bessel J ok {okJ.all()}, Y ok {okY.all()}, "
          f"max width/|H| {np.max((Y.hi - Y.lo) / H):.2e}; sin ok "
          f"{s.contains(np.sin(2.3 * x), 1e-14).all()}, cos ok {c.contains(np.cos(2.3 * x), 1e-14).all()}, "
          f"log ok {L.contains(np.log(x), 1e-15).all()}")
    return okJ.all() and okY.all()


def rand_boxes(m, zlo=0.01, zhi=3.875, smax=20.0):
    z = np.exp(rng.uniform(np.log(zlo), np.log(zhi), m))
    hz = z * 10.0 ** rng.uniform(-5, -2, m)
    s = np.exp(rng.uniform(np.log(1e-3), np.log(smax), m)) * np.maximum(z, 0.1)
    hs = s * 10.0 ** rng.uniform(-3, -0.5, m)
    t = rng.uniform(0, np.pi, m)
    ht = 10.0 ** rng.uniform(-4, -1, m)
    return z, hz, s, hs, t, ht


def check23():
    m = 400
    z, hz, s, hs, t, ht = rand_boxes(m)
    d = C.eval_boxes(z, hz, s, hs, t, ht, debug=True)
    u0 = U(z, s, t)
    ur, ut, uz = derivs(z, s, t)

    def inside(cx, v, sl):
        return (cx.re.contains(v.real, sl) & cx.im.contains(v.imag, sl)).all()
    ok2 = (inside(d["u"], u0, 1e-12) and inside(d["ur"], ur, 1e-11)
           and inside(d["ut"], ut, 1e-11 * (1 + z + s)) and inside(d["Uz"], uz, 1e-11))
    print(f"2. centre enclosures contain SciPy values: {ok2}; max width of u "
          f"{np.max(d['u'].re.hi - d['u'].re.lo):.1e}")
    # 3. second derivatives at random points of each box
    worst = 0.0
    k = 1e-4
    for _ in range(6):
        a = rng.uniform(-1, 1, (3, m))
        zz, ss, tt = z + a[0] * hz, np.maximum(s + a[1] * hs, 0) + 2 * k, t + a[2] * ht
        f = lambda dz, ds, dt: U(zz + dz, ss + ds, tt + dt)
        f0 = f(0, 0, 0)
        Dss = (f(0, k, 0) - 2 * f0 + f(0, -k, 0)) / k ** 2
        Dtt = (f(0, 0, k) - 2 * f0 + f(0, 0, -k)) / k ** 2
        Dzz = (f(k, 0, 0) - 2 * f0 + f(-k, 0, 0)) / k ** 2
        Dst = (f(0, k, k) - f(0, k, -k) - f(0, -k, k) + f(0, -k, -k)) / (4 * k * k)
        Dsz = (f(k, k, 0) - f(-k, k, 0) - f(k, -k, 0) + f(-k, -k, 0)) / (4 * k * k)
        Dtz = (f(k, 0, k) - f(-k, 0, k) - f(k, 0, -k) + f(-k, 0, -k)) / (4 * k * k)
        for val, M in ((Dss, d["Mss"]), (Dtt, d["Mtt"]), (Dzz, d["Mzz"]), (Dst, d["Mst"]),
                       (Dsz, d["Msz"]), (Dtz, d["Mtz"])):
            worst = max(worst, float(np.max(np.abs(val) / M)))
    print(f"3. max |finite-difference 2nd derivative| / M_ij = {worst:.3f} (must be < 1)")
    return ok2 and worst < 1


def check4():
    worst = 0
    for za, zb in [(0.0078125, 0.0087890625), (0.5, 0.53125), (1.0, 1.0625), (2.25, 2.3125),
                   (3.75, 3.875)]:
        R = np.array([2 * za, 4.0, 10.0, 30.0])
        R = R[R > zb]
        F = C.far_bound(za, zb, R)
        for z in np.linspace(za, zb, 5):
            for Ri, Fi in zip(R, F):
                r = Ri * np.array([1, 1.3, 2, 5])[:, None]
                tt = np.linspace(0, np.pi, 721)[None, :]
                us = field(z, r, tt) - np.exp(1j * r * np.cos(tt))
                worst = max(worst, np.abs(us).max() / Fi)
    print(f"4. max sampled |u^s| / far bound = {worst:.3f} (must be <= 1)")
    return worst <= 1


def check5():
    m = 2000
    z, hz, s, hs, t, ht = rand_boxes(m)
    hs = s * 1e-3
    ok, *_ = C.eval_boxes(z, hz, hs, hs, t, ht, force_value=True)
    print(f"5. negative control: value test passed on {int(ok.sum())} of {m} wall-touching boxes (must be 0)")
    return not ok.any()


def check6():
    zs = np.geomspace(1e-8, 0.01, 200)
    gam = np.euler_gamma
    ell = np.log(2 / zs) - gam
    # lemma part A: Delta/(2A) > 1.01 z   with A = (2/pi) ell - 4e-4, Delta = (2/pi) ln2 - 8e-4
    A = 2 / np.pi * ell - 4e-4
    Dl = 2 / np.pi * np.log(2) - 8e-4
    condA = (A >= (1 + Dl ** 2) / Dl) & (Dl / (2 * A) > 1.01 * zs)
    # part B: z (2 ell + pi) < 0.98/3.1
    condB = zs * (2 * ell + np.pi) < 0.98 / 3.1
    # true quantities
    n = np.arange(8)
    truA = []
    for z in zs[::20]:
        e = np.where(n == 0, 1, 2)
        truA.append(np.sum(e * np.abs(jv(n, z)) * np.abs(hankel1(n, 2 * z)) / np.abs(hankel1(n, z))))
    r = zs[::20, None] * np.linspace(1.001, 2, 50)[None, :]
    tt = np.linspace(0, np.pi, 91)
    minB = min(np.min(np.abs(field(z, rr[:, None], tt[None, :])) / (rr[:, None] - z))
               for z, rr in zip(zs[::20], r))
    print(f"6. small-z lemma: inequality A holds {condA.all()}, B holds {condB.all()} on [1e-8,0.01]; "
          f"true far sum at R=2z max {max(truA):.4f} (<1); min |u|/(r-z) on (z,2z] {minB:.3f}")
    return condA.all() and condB.all()


if __name__ == "__main__":
    res = [check1(), check23(), check4(), check5(), check6()]
    print("ALL CHECKS PASSED" if all(res) else "SOME CHECK FAILED")
