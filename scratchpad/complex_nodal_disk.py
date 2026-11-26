"""Complexified soft-disk field: checks for complex-nodal-curves.md.

k = 1, disk radius a, incidence d = (1,0).  Characteristic coordinates
zeta = z1 + i z2, eta = z1 - i z2.  Principal sheet: r = sqrt(zeta*eta)
with Re r > 0, w = e^{i phi} = zeta / r.

  u   = P + us,   P = exp(i (zeta+eta)/2),  us = sum_n beta_n H1_n(r) w^n
  u*  = 1/P + us*, us* = sum_n conj(beta_n) H2_n(r) w^{-n}
  V   = sum_n beta_n J_n(r) w^n   (entire)
  sheet m (m loops of zeta*eta around 0):  us_m = us - 2 m V,
                                            us*_m = us* + 2 m V*

Run:  python -I complex_nodal_disk.py
"""
import mpmath as mp

mp.mp.dps = 30
a = mp.mpf(1)
N = 45
beta = {n: -(1j) ** n * mp.besselj(n, a) / mp.hankel1(n, a) for n in range(-N, N + 1)}


def rw(z, e):
    r = mp.sqrt(z * e)
    if mp.re(r) < 0:
        r = -r
    return r, z / r


def us(z, e, m=0):
    r, w = rw(z, e)
    s = mp.mpc(0)
    for n in range(-N, N + 1):
        s += beta[n] * mp.hankel1(n, r) * w ** n
        if m:
            s += -2 * m * beta[n] * mp.besselj(n, r) * w ** n
    return s


def uss(z, e, m=0):
    r, w = rw(z, e)
    s = mp.mpc(0)
    for n in range(-N, N + 1):
        s += mp.conj(beta[n]) * mp.hankel2(n, r) * w ** (-n)
        if m:
            s += 2 * m * mp.conj(beta[n]) * mp.besselj(n, r) * w ** (-n)
    return s


def P(z, e):
    return mp.exp(1j * (z + e) / 2)


def u(z, e, m=0):
    return P(z, e) + us(z, e, m)


def ustar(z, e, m=0):
    return 1 / P(z, e) + uss(z, e, m)


def ustar_def(z, e):
    """u*(zeta,eta) = conj(u(conj eta, conj zeta)) -- definition."""
    return mp.conj(u(mp.conj(e), mp.conj(z)))


def line(s):
    print(s, flush=True)


line("T1  real points: u* == conj(u), and u* formula == definition")
for x1, x2 in [(1.7, 0.3), (-2.0, 1.1), (0.2, -3.0)]:
    z, e = mp.mpc(x1, x2), mp.mpc(x1, -x2)
    line(f"   x=({x1},{x2})  |u*-conj u|={mp.nstr(abs(ustar(z,e)-mp.conj(u(z,e))),3)}")
for z, e in [(mp.mpc(3, 2), mp.mpc(1, -4)), (mp.mpc(-2, 5), mp.mpc(4, 1))]:
    line(f"   complex pt: |u*_formula - u*_def| = {mp.nstr(abs(ustar(z,e)-ustar_def(z,e)),3)}")

line("T2  complexified boundary zeta*eta = a^2: u = u* = 0, Pi = us*us* = 1")
for z in [mp.mpc(3, 2), mp.mpc(-0.5, 7), mp.mpc(20, -1), mp.mpc(0.05, 0.02)]:
    e = a ** 2 / z
    line(f"   zeta={mp.nstr(z,4):>14}  |u|={mp.nstr(abs(u(z,e)),3)}  |u*|={mp.nstr(abs(ustar(z,e)),3)}"
         f"  |Pi-1|={mp.nstr(abs(us(z,e)*uss(z,e)-1),3)}  |us|={mp.nstr(abs(us(z,e)),3)}")

line("T3  far cone on principal sheet: |Pi| * |r| vs |F F*(phi)| (2/pi), threshold |Pi|<1")
# far-field: us ~ sqrt(2/(pi r)) e^{i(r - pi/4)} sum beta_n (-i)^n w^n
def FFstar(phi):
    w = mp.exp(1j * phi)
    F = sum(beta[n] * (-1j) ** n * w ** n for n in range(-N, N + 1))
    Fs = sum(mp.conj(beta[n]) * (1j) ** n * w ** (-n) for n in range(-N, N + 1))
    return F * Fs * 2 / mp.pi
for T in [0, 1, 2, 3]:
    phi = mp.mpf(0.4) - 1j * T
    for R in [20, 200, 2000]:
        r = mp.mpf(R) * mp.exp(0.3j)
        z, e = r * mp.exp(1j * phi), r * mp.exp(-1j * phi)
        with mp.workdps(160):
            Pi = us(z, e) * uss(z, e)
        line(f"   T={T} |r|={R:5d}: |Pi|={mp.nstr(abs(Pi),4):>10}  |Pi r|={mp.nstr(abs(Pi*r),5):>10}"
             f"  |FF*|={mp.nstr(abs(FFstar(phi)),5):>10}  |zeta|={mp.nstr(abs(z),3)} |eta|={mp.nstr(abs(e),3)}")

import numpy as np
from scipy.special import hankel1 as sh1, hankel2 as sh2, jv as sj
nn = np.arange(-30, 31)
bet = np.array([complex(beta[int(n)]) for n in nn])


def f_np(z, e, m=0, star=False):
    r = np.sqrt(z * e)
    r = np.where(r.real < 0, -r, r)
    w = z / r
    R = r[..., None]; W = w[..., None]
    if not star:
        terms = bet * (sh1(nn, R) - 2 * m * sj(nn, R)) * W ** nn
        return np.exp(1j * (z + e) / 2) + terms.sum(-1)
    terms = np.conj(bet) * (sh2(nn, R) + 2 * m * sj(nn, R)) * W ** (-nn)
    return np.exp(-1j * (z + e) / 2) + terms.sum(-1)


def scale(z, e, m=0):
    return abs(np.exp(-1j * (z + e) / 2)) + abs(f_np(z, e, m, True) - np.exp(-1j * (z + e) / 2))


def slice_roots(eta0, m):
    X, Y = np.meshgrid(np.arange(-16, 16.1, 0.8), np.arange(-16, 16.1, 0.8))
    z = (X + 1j * Y + 0.013 + 0.007j).ravel()
    e = np.full_like(z, eta0)
    h = 1e-6
    for it in range(60):
        f = f_np(z, e, m)
        df = (f_np(z + h, e, m) - f_np(z - h, e, m)) / (2 * h)
        step = f / df
        step = np.where(np.abs(step) > 2, 2 * step / np.abs(step), step)
        z = z - step
    f = f_np(z, e, m)
    ok = (np.abs(f) < 1e-10 * (1 + np.abs(np.exp(1j * (z + e) / 2)))) & (np.abs(z) < 25) \
        & (np.sqrt(z * e).real > 1e-6) & np.isfinite(z)
    out = []
    for q in z[ok]:
        if all(abs(q - p) > 1e-6 for p in out):
            out.append(q)
    return sorted(out, key=abs)


eta0 = 2 + 1j
for m in (0, 1):
    rts = slice_roots(eta0, m)
    rr = np.array(rts)
    ratio = np.abs(f_np(rr, np.full_like(rr, eta0), m, True)) / scale(rr, np.full_like(rr, eta0), m)
    line(f"T{4+2*m}  sheet {m}, slice eta=2+i: {len(rts)} zeros of u_{m}(.,eta0) with |zeta|<25")
    order = np.argsort(ratio)
    for i in order[:4]:
        line(f"   zeta={rr[i]:.8f}  |u*_{m}|/scale={ratio[i]:.2e}")
    line(f"   median |u*|/scale over zeros = {np.median(ratio):.2e}")
line(f"   boundary-curve point a^2/eta0 = {1/eta0:.8f}")

line("T5  sheet 1 (us -> us - 2V): Pi_1 = us_1 us*_1 in the far cone (no decay)")
for R in [20, 60, 200]:
    phi = mp.mpf(0.4)
    r = mp.mpf(R) * mp.exp(0.05j)
    z, e = r * mp.exp(1j * phi), r * mp.exp(-1j * phi)
    with mp.workdps(60):
        Pi0 = us(z, e) * uss(z, e)
        Pi1 = us(z, e, 1) * uss(z, e, 1)
    line(f"   |r|={R:4d} arg r=0.05: |Pi_0|={mp.nstr(abs(Pi0),4):>10}  |Pi_1|={mp.nstr(abs(Pi1),4):>10}")

line("T7  J_0 model (incident J_0, soft disk radius j01, us = 0): v v* = J0^2 vanishes on zeta*eta = j0n^2")
for jn in [mp.besseljzero(0, 1), mp.besseljzero(0, 2)]:
    z = mp.mpc(5, 3)
    e = jn ** 2 / z
    v = mp.besselj(0, mp.sqrt(z * e))
    line(f"   zeta*eta = {mp.nstr(jn**2,6)}: |v|=|v*|={mp.nstr(abs(v),3)}  (|zeta|={mp.nstr(abs(z),3)}, |eta|={mp.nstr(abs(e),3)})")
