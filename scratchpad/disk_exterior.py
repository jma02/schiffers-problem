"""Exact interval certificate: |u^s| < 1 outside a 2D hard disk, 0.6 <= ka <= 1.

Complements disk_equator.py, whose plain triangle bound only reaches ka = 0.62.
Exterior scattered field (k = 1, disk radius z):
    u^s = sum_n eps_n i^n a_n H_n(r) cos(n theta),
    a_n = -J_n'(z)/H_n'(z) = (-q_n^2 + i q_n)/(1 + q_n^2),  q_n = J_n'(z)/Y_n'(z).
The q_n intervals come from disk_equator.bounds.  For each ka-bin:
  * r >= R: |H_n(r)| <= |H_n(R)| (Nicholson), plain triangle bound at the point R;
  * z <= r <= R: closed r-boxes.  Orders 0..2 are bounded jointly and exactly
    in theta: with t = cos(theta) they form c0 + c1 t + c2 (2t^2 - 1),
    bounded on t-subintervals of [-1,1]; orders 3..8 by the triangle bound;
    orders > 8 by the analytic tail of disk_equator (|H_n(r)| <= |H_n(z)|).
Run: python3 -I scratchpad/disk_exterior.py
"""

import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from disk_equator import I, PI, EULER, ln_bounds, usqrt, bounds  # noqa: E402

K = 8
NT = 30


def ln_any(x):
    if x >= 1:
        return ln_bounds(x)
    a, b = ln_bounds(1/x)
    return -b, -a


def ser(coefs, x, tailcoef):
    tot, xp = I(0), I(1)
    for c in coefs:
        tot = tot + c*xp
        xp = xp*x
    t = 2*abs(tailcoef)*xp.mag()
    return tot + I(-t, t)


def hankel_box(rl, rh):
    """Interval enclosures (J_n, Y_n), n = 0..K, for r in [rl, rh], rl > 0, rh <= 4."""
    assert 0 < rl <= rh <= 4
    r = I(rl, rh)
    x = I(rl*rl/4, rh*rh/4)
    pi = I(*PI)
    eg = I(*EULER)
    half = I(rl/2, rh/2)
    J = []
    hp = I(1)
    for n in range(K+1):
        co = [F((-1)**k, factorial(k)*factorial(n+k)) for k in range(NT)]
        J.append(hp*ser(co, x, F(1, factorial(NT)*factorial(n+NT))))
        hp = hp*half
    Hk = [sum(F(1, j) for j in range(1, k+1)) for k in range(NT+2)]
    lo_l, _ = ln_any(rl/2)
    _, hi_l = ln_any(rh/2)
    ln = I(lo_l, hi_l)
    co0 = [F(0)] + [F((-1)**(k+1))*Hk[k]/factorial(k)**2 for k in range(1, NT)]
    Y0 = (I(2)/pi)*((ln+eg)*J[0] + ser(co0, x, Hk[NT]/factorial(NT)**2))
    co1 = [(-2*eg + Hk[k] + Hk[k+1])*F((-1)**k, factorial(k)*factorial(k+1)) for k in range(NT)]
    tail1 = F(2*Hk[NT+1]+2, factorial(NT)*factorial(NT+1))
    S1 = I(0)
    xp = I(1)
    for c in co1:
        S1 = S1 + c*xp
        xp = xp*x
    S1 = S1 + I(-2*tail1*xp.mag(), 2*tail1*xp.mag())
    Y1 = -(I(2)/(pi*r)) + (I(2)/pi)*ln*J[1] - (r/(2*pi))*S1
    Y = [Y0, Y1]
    for n in range(1, K):
        Y.append((I(2*n)/r)*Y[n] - Y[n-1])
    return J, Y


class C:
    """Complex interval."""
    def __init__(self, re, im):
        self.re, self.im = re, im

    def __add__(self, o):
        return C(self.re+o.re, self.im+o.im)

    def __mul__(self, o):
        if isinstance(o, C):
            return C(self.re*o.re - self.im*o.im, self.re*o.im + self.im*o.re)
        return C(self.re*o, self.im*o)

    def mag(self):
        return usqrt(self.re.mag()**2 + self.im.mag()**2)


IPOW = [(1, 0), (0, 1), (-1, 0), (0, -1)]


def certify_bin(zl, zh, rstep, tsub, R):
    bounds(zl, zh, K)
    q, tail = bounds.last
    a = []
    for n in range(K+1):
        den = 1 + q[n].sq()
        a.append(C(I(1)/den - 1, q[n]/den))
    amag = [qq.mag() for qq in q]          # |a_n| = |q_n|/sqrt(1+q_n^2) <= |q_n|
    eps = [1] + [2]*K
    # far region r >= R
    Jf, Yf = hankel_box(R, R)
    far = tail + sum(eps[n]*amag[n]*usqrt(Jf[n].mag()**2 + Yf[n].mag()**2) for n in range(K+1))
    worst = far
    rl = zl
    while rl < R:
        # fine boxes next to the wall, where the supremum sits; coarser further out
        step = rstep if rl < zl + F(1, 4) else 4*rstep
        rh = min(rl + step, R)
        J, Y = hankel_box(rl, rh)
        Hn = [C(J[n], Y[n]) for n in range(K+1)]
        cs = []
        for n in range(3):
            ip = C(I(IPOW[n % 4][0]), I(IPOW[n % 4][1]))
            cs.append(ip*a[n]*Hn[n]*eps[n])
        rest = tail + sum(2*amag[n]*Hn[n].mag() for n in range(3, K+1))
        for j in range(tsub):
            t = I(F(-1) + F(2*j, tsub), F(-1) + F(2*(j+1), tsub))
            p = cs[0] + cs[1]*t + cs[2]*(2*t.sq() - 1)
            worst = max(worst, p.mag() + rest)
        rl = rh
    return worst, far


def adaptive(job):
    zl, zh, depth = job
    rstep, tsub, R = F(1, 200), 48, F(5, 2)
    w, f = certify_bin(zl, zh, rstep, tsub, R)
    if w < 1:
        return [(zl, zh, w, f)]
    assert depth < 6, f"bin [{float(zl)},{float(zh)}] still fails at depth {depth}: {float(w)}"
    mid = (zl + zh)/2
    return adaptive((zl, mid, depth+1)) + adaptive((mid, zh, depth+1))


if __name__ == "__main__":
    from multiprocessing import Pool
    import os
    lo, hi = F(3, 5), F(1)
    nb = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    jobs = [(lo + (hi-lo)*i/nb, lo + (hi-lo)*(i+1)/nb, 0) for i in range(nb)]
    with Pool(os.cpu_count()) as pool:
        leaves = [x for part in pool.map(adaptive, jobs) for x in part]
    leaves.sort()
    assert leaves[0][0] == lo and leaves[-1][1] == hi
    assert all(a[1] == b[0] for a, b in zip(leaves, leaves[1:]))
    worst = max(x[2] for x in leaves)
    far = max(x[3] for x in leaves)
    print(f"2D hard disk exterior: {len(leaves)} adaptive ka-bins cover [0.6, 1]; r-boxes 1/200 "
          f"within 1/4 of the wall, 1/50 beyond, up to R=5/2; 48 cos(theta)-boxes")
    print(f"  sup |u^s| over r >= ka  <= {float(worst):.6f}   (far region r >= R: {float(far):.6f})")
    print("  CERTIFIED" if worst < 1 else "  NOT CERTIFIED")
    assert worst < 1
