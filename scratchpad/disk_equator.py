"""Exact rational interval certificate for the 2D hard-disk one-wave theorem.

See disk-equator.md.  Disk radius z (k = 1).  Normalized quantities, all
bounded as z -> 0 (n >= 1 unless stated):

  Jt_n = n! (2/z)^n J_n(z)            = sum_k n!/(k!(n+k)!) (-z^2/4)^k
  yt_n = -pi z^n Y_n(z) / (2^n (n-1)!),  yt_{n+1} = yt_n - z^2 yt_{n-1}/(4n(n-1)) (n>=2)
  P0   = (pi/2) z^2 Y_0(z),              yt_2 = yt_1 + P0/2
  E_0  = yt_1,  E_1 = yt_1 + P0,  E_n = yt_n - z^2 yt_{n-1}/(2n(n-1)) (n>=2)
         so that Y_n'(z) = 2^n n! E_n/(pi z^(n+1)), Y_0'(z) = 2 E_0/(pi z)
  G_n  = Jt_{n-1} - z^2 Jt_{n+1}/(4n(n+1)),  J_n'(z) = (z/2)^(n-1) G_n/(2 (n-1)!)

  q_0 = -pi z^2 Jt_1/(4 E_0),   q_n = pi z^(2n) G_n/(4^n (n-1)! n! E_n)
  B_0 = 1/(E_0(1+q_0^2)),       B_n = z^n/(2^(n-1) n! E_n (1+q_n^2))
  b_n = B_n (1 + i q_n)  (total-field trace coefficient, b_n = i(2/(pi z))/H_n'(z))
  s_n = |b_n - J_n(z)| = |q_n| |H_n(z)|/sqrt(1+q_n^2).

Tests (all must hold on every bin):
  C_out = sum eps_n s_n < 1,
  rank  = 1 - gamma - d_odd (|q_0| gamma + d_even2) > 0,
          gamma = B_0 z^2 / (2 B_2 (4 - z^2)),
  L/z   = [2 B_1 - sum_{n>=2} 2 n^2 |Im(i^n b_n)|]/z > 0,
  E_n > 0 for all n.
Run: python3 -I scratchpad/disk_equator.py
"""

from fractions import Fraction as F
from math import factorial, isqrt

SCALE = 10**24
PI = (F(314159265358979, 10**14), F(314159265358980, 10**14))
EULER = (F(57721566490153, 10**14), F(57721566490154, 10**14))


class I:
    def __init__(self, a, b=None):
        a, b = F(a), F(a if b is None else b)
        self.lo = F(int(a*SCALE // 1), SCALE)
        self.hi = F(-int(-b*SCALE // 1), SCALE)
        assert self.lo <= self.hi

    def __add__(self, o):
        o = iv(o)
        return I(self.lo+o.lo, self.hi+o.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + -iv(o)

    def __rsub__(self, o):
        return iv(o) + -self

    def __mul__(self, o):
        o = iv(o)
        e = [x*y for x in (self.lo, self.hi) for y in (o.lo, o.hi)]
        return I(min(e), max(e))

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = iv(o)
        assert o.lo > 0, "nonpositive denominator"
        return self * I(1/o.hi, 1/o.lo)

    def sq(self):
        lo = 0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi))
        return I(lo*lo, self.mag()**2)

    def mag(self):
        return max(abs(self.lo), abs(self.hi))


def iv(v):
    return v if isinstance(v, I) else I(v)


def usqrt(q):
    return F(isqrt(int(q*SCALE**2))+1, SCALE)


def ln_bounds(y):
    """Enclosure of ln(y) for rational y >= 1."""
    def atanh_enc(t, terms=60):
        s, p = F(0), t
        for j in range(terms):
            s += p/(2*j+1)
            p *= t*t
        # tail <= p/(2*terms+1) / (1 - t^2)
        return 2*s, 2*(s + p/((2*terms+1)*(1-t*t)))
    l2 = atanh_enc(F(1, 3))
    m = 0
    while y >= 2:
        y /= 2
        m += 1
    t = (y-1)/(y+1)
    a = atanh_enc(t)
    return m*l2[0]+a[0], m*l2[1]+a[1]


def zk_log(lo, hi, k):
    """Interval for z^k ln(z/2) on [lo,hi]; decreasing there when hi <= 2 e^{-1/k}."""
    assert k >= 2 and hi <= F(6, 5)  # 2 e^{-1/k} > 1.21 for k >= 2
    up = F(0) if lo == 0 else -(lo**k)*ln_bounds(2/lo)[0]
    down = -(hi**k)*ln_bounds(2/hi)[1]
    return I(down, up)


def series(coefs, x, tail_scale):
    """sum_k coefs[k] x^k with x an interval >= 0; tail bounded by
    2 |next coefficient bound| x^K (terms decay faster than ratio 1/2)."""
    tot = I(0)
    xp = I(1)
    for c in coefs:
        tot = tot + c*xp
        xp = xp*x
    t = 2*tail_scale*xp.hi
    return tot + I(-t, t)


def bounds(lo, hi, K):
    z = I(lo, hi)
    z2 = I(lo*lo, hi*hi)
    x = z2*F(1, 4)           # z^2/4 as an interval
    pi = I(*PI)
    eg = I(*EULER)
    NT = 12
    # Jt_n for n = 0..K+1
    Jt = []
    for n in range(K+2):
        co = [F((-1)**k*factorial(n), factorial(k)*factorial(n+k)) for k in range(NT)]
        Jt.append(series(co, x, abs(F(factorial(n), factorial(NT)*factorial(n+NT)))))
    H = [sum(F(1, j) for j in range(1, k+1)) for k in range(NT+2)]
    # yt_1 = 1 - (z^2/2) ln(z/2) Jt_1 + (z^2/4) sum (psi(k+1)+psi(k+2)) (-z^2/4)^k/(k!(k+1)!)
    psi_sum = [(-2*eg + H[k] + H[k+1])*F((-1)**k, factorial(k)*factorial(k+1)) for k in range(NT)]
    tail1 = F(2*H[NT+1]+2, factorial(NT)*factorial(NT+1))
    S1 = I(0)
    xp = I(1)
    for c in psi_sum:
        S1 = S1 + c*xp
        xp = xp*x
    S1 = S1 + I(-2*tail1*xp.hi, 2*tail1*xp.hi)
    L2 = zk_log(lo, hi, 2)
    yt1 = 1 - F(1, 2)*L2*Jt[1] + x*S1
    # P0 = z^2 ln(z/2) J0 + gamma z^2 J0 + z^2 sum_{k>=1} (-1)^{k+1} H_k (z^2/4)^k/(k!)^2
    co0 = [F(0)] + [F((-1)**(k+1))*H[k]/factorial(k)**2 for k in range(1, NT)]
    S0 = series(co0, x, H[NT]/factorial(NT)**2)
    P0 = L2*Jt[0] + eg*z2*Jt[0] + z2*S0
    yt = [None, yt1, yt1+F(1, 2)*P0]
    for n in range(2, K+1):
        yt.append(yt[n] - z2*yt[n-1]/(4*n*(n-1)))
    E = [yt1, yt1+P0] + [yt[n] - z2*yt[n-1]/(2*n*(n-1)) for n in range(2, K+1)]
    for e in E:
        assert e.lo > 0
    G = [None] + [Jt[n-1] - z2*Jt[n+1]/(4*n*(n+1)) for n in range(1, K+1)]
    zp = [I(lo**j, hi**j) for j in range(2*K+2)]
    q = [-(pi*z2*Jt[1]/(4*E[0]))]
    for n in range(1, K+1):
        q.append(pi*zp[2*n]*G[n]/(4**n*factorial(n-1)*factorial(n)*E[n]))
    B = [I(1)/(E[0]*(1+q[0].sq()))]
    for n in range(1, K+1):
        B.append(zp[n]/(2**(n-1)*factorial(n)*E[n]*(1+q[n].sq())))
    # beta_n = B_n / z^(n-1)  for n >= 1 (bounded as z -> 0)
    beta = [None] + [I(1)/(2**(n-1)*factorial(n)*E[n]*(1+q[n].sq())) for n in range(1, K+1)]
    # s_n
    s0 = usqrt((q[0]*Jt[0]).mag()**2 + (Jt[1]*P0/(2*E[0])).mag()**2)
    cout = s0
    for n in range(1, K+1):
        rho = pi*zp[2*n]*Jt[n]/(4**n*factorial(n-1)*factorial(n))
        mag = zp[n].hi*G[n].mag()*usqrt(yt[n].mag()**2+rho.mag()**2)
        cout += 2*mag/(2**n*factorial(n)*E[n].lo)
    # analytic tails n > K: yt decreasing, yt_n in [ylo, yhi]
    yhi = max(y.hi for y in yt[1:])
    ylo = yt[K].lo - hi*hi*yhi/(4*(K-1))
    Elo = ylo - hi*hi*yhi/(2*(K+1)*K)
    assert Elo > 0
    n = K+1
    sn = hi**n*usqrt(yhi**2+1)/(2**n*factorial(n)*Elo)   # rho_n <= 1 trivially
    cout += 2*sn*F(4, 3)
    qtail = PI[1]*hi**(2*n)/(4**n*factorial(n-1)*factorial(n)*Elo)
    # L / z
    slope = 2*beta[1].lo
    for m in range(2, K+1):
        v = beta[m]*q[m] if m % 2 == 0 else beta[m]
        slope -= 2*m*m*zp[m-1].hi*v.mag()
    slope -= 2*n*n*hi**(n-1)/(2**(n-1)*factorial(n)*Elo)*F(8, 7)
    # rank margin
    d_odd = max([qtail] + [q[m].mag() for m in range(1, K+1, 2)])
    d_even2 = max([qtail] + [q[m].mag() for m in range(2, K+1, 2)])
    # gamma = B_0 z^2/(2 B_2 (4-z^2)) = B_0/(2 beta_2 z^{-1} ... ): B_2 = z^2 * beta_2/z
    # B_2 = z^2/(2*2*E_2(1+q2^2)) = z^2 * c2, c2 = 1/(4 E_2 (1+q_2^2))
    c2 = I(1)/(4*E[2]*(1+q[2].sq()))
    gamma = (B[0]/(2*c2*(4-z2))).hi
    rank = 1 - gamma - d_odd*(q[0].mag()*gamma + d_even2)
    bounds.last = (q, 2*sn*F(4, 3))
    return cout, rank, slope, gamma, d_odd, q[0].mag()


if __name__ == "__main__":
    # usage: disk_equator.py [top [bins [bottom]]]
    # On [bottom, top] with bottom > 0 only the interior tests (rank, circle
    # slope, E_n > 0) are asserted; the exterior there is disk_exterior.py.
    import sys
    top = F(sys.argv[1]) if len(sys.argv) > 1 else F(31, 50)
    bins = int(sys.argv[2]) if len(sys.argv) > 2 else 1024
    bottom = F(sys.argv[3]) if len(sys.argv) > 3 else F(0)
    assert top <= 1, "the interior monotonicity of w_1 needs ka <= 1"
    K = 8
    rows = [bounds(bottom + (top-bottom)*i/bins, bottom + (top-bottom)*(i+1)/bins, K)
            for i in range(bins)]
    cout, rank, slope, gamma, dodd, q0 = zip(*rows)
    print(f"2D hard disk: {bins} closed rational bins cover {float(bottom)} <= ka <= {float(top)}, "
          f"orders 0..{K} plus analytic tails")
    print(f"  triangle exterior bound {float(max(cout)):.8f}; monopole ratio gamma <= {float(max(gamma)):.8f}")
    print(f"  max |q_odd| <= {float(max(dodd)):.8f}; max |q_0| <= {float(max(q0)):.8f}")
    print(f"  inner-segment rank margin >= {float(min(rank)):.8f}; circle slope/(ka) >= {float(min(slope)):.8f}")
    ok = min(rank) > 0 and min(slope) > 0 and (bottom > 0 or max(cout) < 1)
    print("  CERTIFIED" + (" (interior tests only)" if bottom > 0 else "") if ok else "  NOT CERTIFIED")
    assert ok
