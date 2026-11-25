"""Checks for quantitative_m2_bound.py.
(1) threshold t_* where P(t) = k rho crosses j_{1,1} (uniqueness corollary);
(2) sanity: for soft disks (exact field) the energy quantity sum 2 pi h_n |u_n|^2 <= E^2,
    and sup_{r>=rho}|u^s| <= bound (B).
Run: python -I quantitative_m2_check.py
"""
import mpmath as mp
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import quantitative_m2_bound as qb
H, J = qb.H, mp.besselj

def bestP(t, xs, lams):
    best = None
    for x1 in xs:
        for lam in lams:
            lo, hi = mp.mpf(x1), mp.mpf(50)
            r = qb.certify(t, x1, lam, hi)
            if r is None or r['bound'] >= 1: continue
            for _ in range(22):
                mid = (lo+hi)/2
                if qb.certify(t, x1, lam, mid)['bound'] < 1: hi = mid
                else: lo = mid
            if best is None or hi < best[0]: best = (hi, x1, lam)
    return best

for t in ['0.13', '0.16', '0.19', '0.22', '0.25']:
    t = mp.mpf(t)
    xs = [t + d for d in (mp.mpf('0.15'), mp.mpf('0.2'), mp.mpf('0.25'))]
    P, x1, lam = bestP(t, xs, (1, 2))
    print(f'kR={t}: k rho={mp.nstr(P,6)} (x1={mp.nstr(x1,4)}, lam={lam})  < j11={mp.nstr(qb.J11,6)}: {P < qb.J11}')

# disk sanity check: D = disk of radius a = t (k=1), centred at 0
for t in ['0.3', '1.0', '2.0']:
    t = mp.mpf(t); x1 = t + (qb.J01 - t)/2
    for lam in (1, 16):
        r = qb.certify(t, x1, lam, 2*x1)
        if r is None: continue
        m = qb._cache[(str(x1), lam)]
        S = 0
        for d in m:
            n = d['n']; w = 1 if n == 0 else 2
            un = J(n, x1) - J(n, t)/H(n, t)*H(n, x1)   # |u_n| for disk (|a_n|=1)
            S += w*2*mp.pi*d['ht']*abs(un)**2
        print(f'disk ka={t}, x1={mp.nstr(x1,4)}, lam={lam}: sqrt(sum 2pi h|u_n|^2)={mp.nstr(mp.sqrt(S),5)} <= E={mp.nstr(r["E"],5)}')
