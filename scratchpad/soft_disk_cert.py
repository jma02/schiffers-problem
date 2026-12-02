"""Interval certificate: the exterior field of a 2D sound-soft disk has no zeros.

Total field (k = 1, disk radius z, incidence along theta = 0):
    u(r,theta) = e^{i r cos theta} - sum_n eps_n i^n b_n(z) H_n(r) cos(n theta),
    b_n = J_n(z)/H_n(z),  H_n = H_n^{(1)},  eps_0 = 1, eps_n = 2.
Claim certified here: for every z in [ZLO, ZHI] = [2^-7, 3.875] and every
r > z, theta, u(r,theta) != 0.  (soft-disk-2d.md; z <= 0.01 is also covered
by an analytic lemma there.)

Variables (z, s, theta), s = r - z >= 0, theta in [0, pi] (u is even in theta).
For each z-bin:
  * far field r >= R0: |u^s| <= sum_n eps_n sup_z|b_n| |H_n(R0)| + tail < 1
    (|H_n(r)| decreases in r, Nicholson);
  * boxes touching the wall (s in [0, 2h_s]): U(s,.) = int_0^s U_s, and a
    disk enclosure of U_s = u_r over the box that excludes 0;
  * other boxes: second-order Taylor bound around the centre,
      |U(c)| > sum_i |D_i U(c)| h_i + 1/2 sum_ij M_ij h_i h_j,
    with D_i U(c) enclosed at the centre and M_ij bounding the second
    derivatives on the box via Nicholson monotonicity;
  * orders n > N are bounded analytically (|b_n H_n(r)| <= |J_n(z)|,
    |H_{n+1}(z)| >= (2n/z - 1)|H_n(z)|).
All arithmetic: soft_disk_cert_ia (outward-rounded intervals; no libm
sin/cos/log/exp; pow only inside bounds with a 1e-12 relative safety factor).

Run: python3 -I scratchpad/soft_disk_cert.py [nproc [zlo zhi]]
     default [2^-7, 3.875]: about 15 s on 8 cores, 0.84 million boxes.
"""
import sys
import time
from math import factorial
from pathlib import Path
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from soft_disk_cert_ia import (Iv, Cx, PI, sincos, bessel_all, dn, up)  # noqa: E402

N = 20
EPS = np.array([1.0] + [2.0] * N)
NN = np.arange(N + 1, dtype=float)
THMAX = 3217 / 1024                    # > pi, dyadic
PIHI = float(PI.hi)
ZLO, ZHI = 2.0 ** -7, 3.875
SAFE = 1 + 1e-12


def U(x):
    """Upper rounding for nonnegative float expressions with few operations."""
    return up(np.asarray(x) * SAFE)


def D(x):
    return dn(np.asarray(x) / SAFE)


def tJ(z1, n):
    return (z1 / 2.0) ** n / factorial(n) * SAFE


def uniq_eval(vals, fn):
    """Evaluate fn on unique float values; return per-element index and results."""
    uv, inv = np.unique(vals, return_inverse=True)
    return inv, fn(uv)


def habs(x_float, lower):
    """|H_n(x)|, n = 0..N, at float points: upper (lower=False) or lower bounds."""
    J, Y = bessel_all(Iv(x_float), N)
    h = Cx(J, Y)
    return h.abslo() if lower else h.absup()


def zdata(zc):
    J, Y = bessel_all(Iv(zc), N, jfull=True)
    H = Cx(J, Y)
    b = Cx(J) / H
    H2 = H * H
    bp = (H2 * (Iv(zc) * PI)).recip().timesi(1) * (-2.0)   # -2i/(pi z H^2)
    return b, bp


def eval_boxes(zc, hz, sc, hs, tc, ht, force_value=False, debug=False):
    B = zc.shape[0]
    z0 = dn(zc - hz)
    z1 = up(zc + hz)
    # --- z data -----------------------------------------------------------
    iz, (b, bp) = uniq_eval(zc, zdata)
    b, bp = b[:, iz], bp[:, iz]
    i0, hz0 = uniq_eval(z0, lambda v: habs(v, False))
    hz0 = hz0[:, i0]                                  # upper |H_n(z0)|
    i1, Hz1 = uniq_eval(z1, lambda v: habs(v, True))
    Hz1 = Hz1[:, i1]                                  # lower |H_n(z1)|
    babs = b.absup()
    Bp = U(2.0 / (PI_LO * z0 * D(Hz1 * Hz1)))
    hm1 = np.vstack([hz0[1:2], hz0[:-1]])              # |H_{n-1}|, H_{-1} = -H_1
    Bpp = U(2.0 / (PI_LO * z0 * z0 * D(Hz1 * Hz1))
            + 4.0 * U(hm1 + NN[:, None] * hz0 / z0) / (PI_LO * z0 * D(Hz1 ** 3)))
    Bsup = U(babs + hz * Bp)
    # --- radii ------------------------------------------------------------
    rcf = zc + sc
    ir, (Jr, Yr) = uniq_eval(rcf, lambda v: bessel_all(Iv(dn(v), up(v)), N))
    Hr = Cx(Jr[:, ir], Yr[:, ir])
    rc = Iv(dn(rcf), up(rcf))
    slo = np.maximum(dn(sc - hs), 0.0)
    rlo = dn(z0 + slo)
    il, hr = uniq_eval(rlo, lambda v: habs(v, False))
    hr = hr[:, il]                                    # upper |H_n(r)| on box
    rhi = up(z1 + up(sc + hs))
    # --- angles -----------------------------------------------------------
    it, (sn, cs) = uniq_eval(tc, lambda v: sincos(Iv(v)[None, :] * NN[:, None]))
    sn, cs = sn[:, it], cs[:, it]
    st, ct = sn[1], cs[1]
    # --- centre values ----------------------------------------------------
    ps, pc = sincos(rc * ct)
    ui = Cx(pc, ps)
    us = Cx(Iv(np.zeros(B)))
    usr = Cx(Iv(np.zeros(B)))
    ust = Cx(Iv(np.zeros(B)))
    usz = Cx(Iv(np.zeros(B)))
    irc = rc.recip()
    for n in range(N + 1):
        Hn = Hr[n]
        Hpn = (-Hr[1]) if n == 0 else (Hr[n - 1] - Hn * (irc * float(n)))
        bn = b[n]
        bH = bn * Hn
        c = EPS[n]
        us = us + (bH * cs[n]).timesi(n) * c
        usr = usr + ((bn * Hpn) * cs[n]).timesi(n) * c
        if n:
            ust = ust + (bH * sn[n]).timesi(n) * (c * n)
        usz = usz + ((bp[n] * Hn) * cs[n]).timesi(n) * c
    u = ui - us
    ur = (ui * ct).timesi(1) - usr
    ut = (ui * (rc * st)).timesi(3) + ust
    uz = -usz
    Uz = ur + uz
    # --- tails n > N --------------------------------------------------------
    t1 = tJ(z1, N + 1)
    n1 = N + 1.0
    T0 = U(4 * t1)
    T1 = U(4 * t1 * (1 + n1 / z0))
    T2 = U(4 * t1 * n1)
    q = D(2 * N / z1 - 1)
    gq = U(q / ((q - 1) ** 2) / Hz1[N])                # sum_j j q^-j / |H_N(z1)|
    T3 = U(4 / (PI_LO * z0) * gq)
    tMrr = U(4 * t1 * ((1 + n1 / z0) / z0 + n1 * n1 / (z0 * z0)))
    tMrt = U(4 * t1 * n1 * (1 + n1 / z0))
    tMtt = U(4 * t1 * n1 * n1)
    tMrz = U(4 / (PI_LO * z0) * (1 + n1 / z0) * gq)
    tMtz = U(4 / (PI_LO * z0) * n1 * gq)
    tMzz = U(2 * (2 / (PI_LO * z0 * z0) + 4 * (1 + n1 / z0) / (PI_LO * z0)) * gq)
    # --- second-derivative bounds on the box --------------------------------
    hm1 = np.vstack([hr[1:2], hr[:-1]])
    hp = U(hm1 + NN[:, None] * hr / rlo)
    hpp = U(hp / rlo + np.maximum(1.0, (NN[:, None] / rlo) ** 2) * hr)
    E = EPS[:, None]
    Mrr_s = U(np.sum(E * Bsup * hpp, 0)) + tMrr
    Mrt_s = U(np.sum(E * Bsup * NN[:, None] * hp, 0)) + tMrt
    Mtt_s = U(np.sum(E * Bsup * NN[:, None] ** 2 * hr, 0)) + tMtt
    Mrz_s = U(np.sum(E * Bp * hp, 0)) + tMrz
    Mtz_s = U(np.sum(E * Bp * NN[:, None] * hr, 0)) + tMtz
    Mzz_s = U(np.sum(E * Bpp * hr, 0)) + tMzz
    # The dyadic mesh ends slightly above pi. Bound distance to pi on
    # both sides, including when a Taylor center lies beyond pi.
    theta_hi = up(tc + ht)
    dist_pi = np.maximum(up(PIHI - dn(tc - ht)), up(theta_hi - PI_LO))
    S = np.minimum(1.0, np.minimum(theta_hi, dist_pi))
    Mrr = U(1.0 + Mrr_s)
    Mrt = U(S * (1 + rhi) + Mrt_s)
    Mtt = U(rhi + rhi * rhi * S * S + Mtt_s)
    Mss, Mst, Mtt_ = Mrr, Mrt, Mtt
    Msz = U(Mrr + Mrz_s)
    Mtz = U(Mrt + Mtz_s)
    Mzz = U(Mrr + 2 * Mrz_s + Mzz_s)
    # --- tests ------------------------------------------------------------
    wall = (slo <= 0.0) & (not force_value)
    # wall: |u_r(c)| > Mss hs + Mst ht + Msz hz
    wl = D(ur.abslo() - T1)
    wc = np.stack([Mss * hs, Mst * ht, Msz * hz])
    wsub = U(np.sum(wc, 0))
    # value: |u(c)| > sum |D_i| h_i + 1/2 sum M_ij h_i h_j
    vl = D(u.abslo() - T0)
    a_s = U(ur.absup() + T1)
    a_t = U(ut.absup() + T2)
    a_z = U(Uz.absup() + T1 + T3)
    cs_ = U(a_s * hs + 0.5 * (Mss * hs * hs + Mst * hs * ht + Msz * hs * hz))
    ct_ = U(a_t * ht + 0.5 * (Mst * hs * ht + Mtt_ * ht * ht + Mtz * ht * hz))
    cz_ = U(a_z * hz + 0.5 * (Msz * hs * hz + Mtz * ht * hz + Mzz * hz * hz))
    vc = np.stack([cs_, ct_, cz_])
    vsub = U(np.sum(vc, 0))
    ok = np.where(wall, wl > wsub, vl > vsub)
    contrib = np.where(wall[None, :], wc, vc)
    margin = np.where(wall, wl - wsub, vl - vsub)
    if debug:
        return dict(u=u, ur=ur, ut=ut, Uz=Uz, Mss=Mss, Mst=Mst, Mtt=Mtt_, Msz=Msz, Mtz=Mtz,
                    Mzz=Mzz, ok=ok, wall=wall)
    return ok, contrib, margin, wall, wl, vl


PI_LO = float(PI.lo)


def far_bound(za, zb, R):
    """Upper bound of sup_{z in [za,zb], r >= R} |u^s| (R float array)."""
    zc, hz = np.array([(za + zb) / 2]), np.array([(zb - za) / 2])
    z0, z1 = dn(zc - hz), up(zc + hz)
    b, _ = zdata(zc)
    Hz1 = habs(z1, True)
    Bp = U(2.0 / (PI_LO * z0 * D(Hz1 * Hz1)))
    Bsup = U(b.absup() + hz * Bp)                      # (N+1, 1)
    hR = habs(np.asarray(R, float), False)             # (N+1, nR)
    return U(np.sum(EPS[:, None] * Bsup * hR, 0) + 4 * tJ(z1[0], N + 1))


def dyadic_up(x, k=10):
    return np.ceil(x * 2 ** k) / 2 ** k


def run_bin(args):
    za, zb, maxboxes = args
    t0 = time.time()
    # far field radius
    cand = dyadic_up(za * 1.001 + np.geomspace(1e-3, 60, 400) * max(za, 0.05))
    cand = cand[cand >= zb]                           # Nicholson tail needs R0 >= z
    F = far_bound(za, zb, cand)
    good = np.where(F < 0.9)[0]
    if len(good) == 0:
        return dict(za=za, zb=zb, ok=False, why="far field")
    k = good[0]
    # make sure every larger candidate is also fine (monotone in R anyway)
    R0 = float(cand[k])
    Fv = float(F[k])
    Smax = float(dyadic_up(R0 - za, 6))
    # initial boxes: z bin x s in [0,Smax] split geometrically x theta [0,THMAX]
    zc0, hz0 = (za + zb) / 2, (zb - za) / 2
    edges = [0.0]
    e = Smax
    while e > 1e-3 * za:
        edges.append(e)
        e = e / 2
    edges = sorted(set(edges))
    nt = 16
    th = THMAX / nt
    Z, HZ, SC, HS, TC, HT = [], [], [], [], [], []
    for a, bnd in zip(edges[:-1], edges[1:]):
        for j in range(nt):
            Z.append(zc0); HZ.append(hz0)
            SC.append((a + bnd) / 2); HS.append((bnd - a) / 2)
            TC.append(th * (j + 0.5)); HT.append(th / 2)
    Q = [np.array(v) for v in (Z, HZ, SC, HS, TC, HT)]
    nbox = 0
    nwall = 0
    minmarg_w = np.inf
    minmarg_v = np.inf
    min_ur = np.inf
    rounds = 0
    while Q[0].size:
        rounds += 1
        BS = 40000
        nxt = [[] for _ in range(6)]
        for st in range(0, Q[0].size, BS):
            chunk = [v[st:st + BS] for v in Q]
            ok, contrib, margin, wall, wl, vl = eval_boxes(*chunk)
            nbox += int(ok.sum())
            nwall += int((ok & wall).sum())
            if (ok & wall).any():
                minmarg_w = min(minmarg_w, float(margin[ok & wall].min()))
                min_ur = min(min_ur, float(wl[ok & wall].min()))
            if (ok & ~wall).any():
                minmarg_v = min(minmarg_v, float(margin[ok & ~wall].min()))
            bad = ~ok
            if not bad.any():
                continue
            zc, hz, sc, hs, tc, ht = [v[bad] for v in chunk]
            d = np.argmax(contrib[:, bad], 0)
            for dim, (cv, hv) in enumerate(((sc, hs), (tc, ht), (zc, hz))):
                m = d == dim
                if not m.any():
                    continue
                parts = [zc[m], hz[m], sc[m], hs[m], tc[m], ht[m]]
                for sgn in (-1.0, 1.0):
                    p = [x.copy() for x in parts]
                    ci, hi = {0: (2, 3), 1: (4, 5), 2: (0, 1)}[dim]
                    p[hi] = parts[hi] / 2
                    p[ci] = parts[ci] + sgn * parts[hi] / 2
                    for j in range(6):
                        nxt[j].append(p[j])
        Q = [np.concatenate(v) if v else np.array([]) for v in nxt]
        if nbox + Q[0].size > maxboxes or rounds > 60:
            return dict(za=za, zb=zb, ok=False, why="box budget", nbox=nbox,
                        pending=int(Q[0].size), R0=R0)
    return dict(za=za, zb=zb, ok=True, R0=R0, far=Fv, nbox=nbox, nwall=nwall,
                minmarg_w=minmarg_w, minmarg_v=minmarg_v, min_ur=min_ur,
                rounds=rounds, sec=time.time() - t0)


def bins(zlo=ZLO, zhi=ZHI):
    """Dyadic z-bins covering [zlo, zhi]: 8 per octave below 1/2, 16 above."""
    ed = []
    for m in range(-7, 4):
        per = 8 if m < -1 else 16
        for j in range(per):
            ed.append(2.0 ** m * (1 + j / per))
    ed.append(16.0)
    ed = [e for e in ed if zlo <= e <= zhi] + [zlo, zhi]
    ed = sorted(set(ed))
    return list(zip(ed[:-1], ed[1:]))


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    zlo = float(sys.argv[2]) if len(sys.argv) > 2 else ZLO
    zhi = float(sys.argv[3]) if len(sys.argv) > 3 else ZHI
    assert zlo >= ZLO and zhi <= 12.0
    t0 = time.time()
    tasks = [(a, b, 3_000_000) for a, b in bins(zlo, zhi)]
    tasks.sort(key=lambda t: -t[0])
    allok = True
    tot = 0
    res_all = []
    with Pool(nproc) as pool:
        for res in pool.imap_unordered(run_bin, tasks):
            res_all.append(res)
            if res["ok"]:
                tot += res["nbox"]
                print(f"[{res['za']:.6f},{res['zb']:.6f}] R0={res['R0']:.4f} far<={res['far']:.4f} "
                      f"boxes={res['nbox']} wall={res['nwall']} min|u_r|wall>={res['min_ur']:.4g} "
                      f"minmarg wall={res['minmarg_w']:.3g} value={res['minmarg_v']:.3g} "
                      f"{res['sec']:.1f}s", flush=True)
            else:
                allok = False
                print("FAILED", res, flush=True)
    print(f"total boxes {tot}, wall time {time.time() - t0:.1f}s")
    print("CERTIFIED: u != 0 for r > z, all z in [%g, %g]" % (zlo, zhi) if allok else "NOT CERTIFIED")


if __name__ == "__main__":
    main()
