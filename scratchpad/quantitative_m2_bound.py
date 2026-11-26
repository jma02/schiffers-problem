"""Uniform bound on the scattered field of ALL sound-soft obstacles D in B_R (2D),
valid for kR < j_{0,1}.  See quantitative-m2.md, Section 3.

Units k = 1.  x1 = k R1 with R < R1, x1 < j01.  lam >= 0 is the mixing parameter
(Re a - lam Im a).  Everything is mode-separated on the disk B_{R1}.

Exploratory floating-point implementation, not a certificate: the G^2 sum
omits its infinite tail, and the original tail-weight estimate below was
not proved.  For a fully certified, sharper small-reference result use
quantitative_m2_cert.py and quantitative-trace.md (kR < 0.92).

Diagnostic outputs, for given t = kR:
  theta  coercivity constant,  E  bound on (sum_n 2 pi h_n |u_n(R1)|^2)^(1/2),
  P      a radius k*rho such that |u^s| < 1 on |x| >= rho (so u has no zeros there).
Run:  python -I quantitative_m2_bound.py
"""
import mpmath as mp
mp.mp.dps = 20
J, Y = mp.besselj, mp.bessely
def H(n, x): return mp.hankel1(n, x)
def dH(n, x): return (H(n-1, x) - H(n+1, x))/2
def dJ(n, x): return (J(n-1, x) - J(n+1, x))/2
J01 = mp.besseljzero(0, 1)
J11 = mp.besseljzero(1, 1)
NMAX = 40
JP21 = mp.besseljzero(2, 1, derivative=1)

def modes(x1, lam):
    out = []
    for n in range(NMAX+1):
        h = H(n, x1); a2 = abs(h)**2
        sig = -x1*mp.re(dH(n, x1)*mp.conj(h))/a2      # R1 * Re(-Lambda_n) > 0
        tau = 2/(mp.pi*a2)                             # R1 * Im(Lambda_n) > 0
        ht = sig + lam*tau
        # first Robin eigenvalue s_n of mode n with parameter ht:  s J_n'(s) + ht J_n(s) = 0
        if n <= 1:
            f = lambda s: s*dJ(n, s) + ht*J(n, s)
            lo = mp.mpf('1e-8') if n == 0 else mp.besseljzero(n, 1, derivative=1)
            hi = mp.besseljzero(n, 1)
            # f(lo)>0 (for n=0: f ~ ht>0) and f(hi) = hi*J_n'(hi) < 0; bisection
            a, b = lo + mp.mpf('1e-12'), hi - mp.mpf('1e-12')
            assert f(a) > 0 and f(b) < 0
            for _ in range(70):
                c = (a+b)/2
                if f(c) > 0: a = c
                else: b = c
            s = a          # lower end: s_n >= a
        else:
            s = JP21       # Robin eigenvalue >= Neumann eigenvalue j'_{n,1} >= j'_{2,1}
        out.append(dict(n=n, H=abs(h), ht=ht, s=s, theta=1 - x1**2/s**2, J=abs(J(n, x1))))
    return out

_cache = {}
def certify(t, x1, lam, P):
    assert t < x1 < J01
    key = (str(x1), lam)
    if key not in _cache: _cache[key] = modes(x1, lam)
    m = _cache[key]
    theta = min(d['theta'] for d in m)
    if theta <= 0: return None
    w = lambda n: 1 if n == 0 else 2       # modes +n and -n
    G2 = sum(w(d['n'])*8/(mp.pi*d['H']**2*d['ht']) for d in m)
    E = mp.sqrt(1 + lam**2)*mp.sqrt(G2)/theta
    S1 = 0; S2 = 0
    for d in m:
        c = abs(H(d['n'], P))/d['H']
        S1 += w(d['n'])*c**2/(2*mp.pi*d['ht'])
        S2 += w(d['n'])*d['J']*c
    # tail n > NMAX: c_n <= c_NMAX * q^(n-NMAX), q from recurrence bounds; ht_n >= ht_NMAX/2 (crude, h_n ~ n);
    n0 = NMAX
    q = (2*n0/P + 1)/(2*n0/x1 - 1)
    assert q < 1
    cN = abs(H(n0, P))/m[-1]['H']
    tail1 = 2*cN**2*q**2/(1 - q**2)/(2*mp.pi*m[-1]['ht']/2)
    tail2 = 2*m[-1]['J']*cN*q/(1 - q)
    bound = E*mp.sqrt(S1 + tail1) + S2 + tail2
    return dict(theta=theta, G=mp.sqrt(G2), E=E, bound=bound)

def best_P(t, grid_x=8, lams=(0, 1, 4, 16, 64, 256)):
    best = None
    for i in range(1, grid_x+1):
        x1 = t + (J01 - t)*mp.mpf(i)/(grid_x+1)
        for lam in lams:
            # bisection in P for bound < 1
            lo, hi = x1, mp.mpf(1e5)
            r = certify(t, x1, lam, hi)
            if r is None or r['bound'] >= 1: continue
            for _ in range(25):
                mid = mp.sqrt(lo*hi)
                rr = certify(t, x1, lam, mid)
                if rr['bound'] < 1: hi = mid
                else: lo = mid
            if best is None or hi < best[0]:
                best = (hi, x1, lam, certify(t, x1, lam, hi))
    return best

if __name__ == '__main__':
    print('j01 =', mp.nstr(J01, 8), ' j11 =', mp.nstr(J11, 8), ' y01 =', mp.nstr(mp.besselyzero(0, 1), 8))
    # sanity: lam=0 coercive iff Y0(x1) < 0
    for x1 in [mp.mpf('0.85'), mp.mpf('0.93')]:
        th = modes(x1, 0)[0]['theta']
        print(f'lam=0, x1={x1}: theta_0={mp.nstr(th,6)}, Y0(x1)={mp.nstr(Y(0,x1),6)}')
    print(f"{'kR':>6} {'k rho':>10} {'x1=kR1':>8} {'lam':>5} {'theta':>9} {'E':>10}")
    for t in ['0.05', '0.1', '0.2', '0.3', '0.5', '0.8', '1.0', '1.5', '2.0', '2.3', '2.38']:
        t = mp.mpf(t)
        b = best_P(t)
        if b is None:
            print(f'{mp.nstr(t,3):>6}  no certificate'); continue
        P, x1, lam, r = b
        print(f"{mp.nstr(t,3):>6} {mp.nstr(P,6):>10} {mp.nstr(x1,4):>8} {lam:>5} {mp.nstr(r['theta'],3):>9} {mp.nstr(r['E'],4):>10}")
