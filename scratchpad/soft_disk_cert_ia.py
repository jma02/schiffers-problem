"""Vectorised floating-point interval arithmetic and rigorous Bessel enclosures.

Used by soft_disk_cert.py.  Every operation returns an interval [lo, hi]
(NumPy arrays) that contains the exact real result whenever the inputs
contain the exact operands.  Outward rounding: after each IEEE-754
round-to-nearest operation (+, -, *, /, sqrt are correctly rounded) the
endpoints are moved one ulp outward with np.nextafter.  No libm sin,
cos, log or exp is used: those are computed from Taylor/atanh series in
interval arithmetic with explicit remainders, after an interval range
reduction.  libm pow (x**k) appears only in remainder/tail bounds that
carry an explicit safety factor (2, or 1 + 1e-12 relative), far above
its sub-ulp error.

Bessel functions (k = 1):
  * x < XS = 12: ascending series (DLMF 10.2.2, 10.8.1) with geometric
    remainder bounds;
  * x >= XS: Hankel asymptotic expansion of P, Q for nu = 0, 1 (DLMF
    10.17.3-4); the remainder is bounded by the first neglected term
    (DLMF 10.17(iii), Watson 7.32), doubled for safety;
  * higher orders by forward recurrence (always for Y_n; for J_n only
    where absolute accuracy relative to |H_n| suffices).  J_n(x) with
    full relative accuracy for every order is available from the series
    (jseries), used at the disk radius z.
"""
import numpy as np
from fractions import Fraction as F
from math import factorial

INF = np.inf


def dn(x):
    return np.nextafter(x, -INF)


def up(x):
    return np.nextafter(x, INF)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = np.asarray(lo, dtype=float)
        self.lo = lo
        self.hi = lo if hi is None else np.asarray(hi, dtype=float)

    # --- arithmetic -------------------------------------------------------
    def __add__(self, o):
        if isinstance(o, Iv):
            return Iv(dn(self.lo + o.lo), up(self.hi + o.hi))
        return Iv(dn(self.lo + o), up(self.hi + o))
    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        if isinstance(o, Iv):
            return Iv(dn(self.lo - o.hi), up(self.hi - o.lo))
        return Iv(dn(self.lo - o), up(self.hi - o))

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, Iv):
            a, b, c, d = self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi
            lo = np.minimum(np.minimum(a, b), np.minimum(c, d))
            hi = np.maximum(np.maximum(a, b), np.maximum(c, d))
            return Iv(dn(lo), up(hi))
        o = np.asarray(o, dtype=float)          # exact float scalar/array
        a, b = self.lo * o, self.hi * o
        return Iv(dn(np.minimum(a, b)), up(np.maximum(a, b)))
    __rmul__ = __mul__

    def recip(self):
        if np.any((self.lo <= 0) & (self.hi >= 0)):
            raise ZeroDivisionError("interval contains 0")
        return Iv(dn(1.0 / self.hi), up(1.0 / self.lo))

    def __truediv__(self, o):
        if isinstance(o, Iv):
            return self * o.recip()
        o = np.asarray(o, dtype=float)          # exact nonzero float
        a, b = self.lo / o, self.hi / o
        return Iv(dn(np.minimum(a, b)), up(np.maximum(a, b)))

    def __rtruediv__(self, o):
        return self.recip() * o

    def sqr(self):
        a, b = self.lo * self.lo, self.hi * self.hi
        hi = up(np.maximum(a, b))
        lo = np.where((self.lo <= 0) & (self.hi >= 0), 0.0, dn(np.minimum(a, b)))
        return Iv(np.maximum(lo, 0.0), hi)

    def sqrt(self):
        return Iv(np.maximum(dn(np.sqrt(np.maximum(self.lo, 0.0))), 0.0), up(np.sqrt(self.hi)))

    def mag(self):
        return np.maximum(np.abs(self.lo), np.abs(self.hi))

    def mig(self):
        return np.where((self.lo <= 0) & (self.hi >= 0), 0.0, np.minimum(np.abs(self.lo), np.abs(self.hi)))

    def __getitem__(self, k):
        return Iv(self.lo[k], self.hi[k])

    def mid(self):
        return 0.5 * (self.lo + self.hi)

    def contains(self, v, slack=0.0):
        return (self.lo - slack <= v) & (v <= self.hi + slack)

    def hull(self, o):
        return Iv(np.minimum(self.lo, o.lo), np.maximum(self.hi, o.hi))


def const(s):
    """Enclosure of a real given by an exact Fraction or a decimal string."""
    f = float(F(s))                             # correctly rounded
    return Iv(dn(f), up(f))


def ivsum(terms):
    out = terms[0]
    for t in terms[1:]:
        out = out + t
    return out


def usum(arr, axis=0):
    """Upper bound for a sum of nonnegative floats."""
    n = arr.shape[axis]
    s = np.sum(arr, axis=axis)
    return up(s * (1 + 4e-16 * (n + 2)))      # pairwise summation error < n*eps*sum


PI = const("3.14159265358979323846264338327950288419716939937510")
PIO2 = const(F("1.57079632679489661923132169163975144209858469968755"))
GAMMA = const("0.57721566490153286060651209008240243104215933593992")
LN2 = const("0.69314718055994530941723212145817656807550013436026")
SQ2 = const("1.41421356237309504880168872420969807856967187537694")
PI_F = 3.141592653589793


class Cx:
    """Rectangular complex interval re + i im."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=None):
        self.re = re
        self.im = im if im is not None else Iv(np.zeros_like(re.lo))

    def __add__(self, o):
        if isinstance(o, Cx):
            return Cx(self.re + o.re, self.im + o.im)
        return Cx(self.re + o, self.im)
    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, Cx):
            return Cx(self.re - o.re, self.im - o.im)
        return Cx(self.re - o, self.im)

    def __neg__(self):
        return Cx(-self.re, -self.im)

    def __mul__(self, o):
        if isinstance(o, Cx):
            return Cx(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        return Cx(self.re * o, self.im * o)     # o: Iv or exact float
    __rmul__ = __mul__

    def timesi(self, k=1):
        k %= 4
        if k == 0:
            return self
        if k == 1:
            return Cx(-self.im, self.re)
        if k == 2:
            return -self
        return Cx(self.im, -self.re)

    def abs2(self):
        return self.re.sqr() + self.im.sqr()

    def recip(self):
        d = self.abs2()
        return Cx(self.re / d, -(self.im / d))

    def __truediv__(self, o):
        if isinstance(o, Cx):
            return self * o.recip()
        return Cx(self.re / o, self.im / o)

    def absup(self):
        a, b = self.re.mag(), self.im.mag()
        return up(np.sqrt(up(up(a * a) + up(b * b))))

    def abslo(self):
        a, b = self.re.mig(), self.im.mig()
        squared_lower = np.maximum(0.0, dn(dn(a * a) + dn(b * b)))
        return np.maximum(0.0, dn(np.sqrt(squared_lower)))

    def __getitem__(self, k):
        return Cx(self.re[k], self.im[k])


# ---------------------------------------------------------------------------
# elementary functions
_SINC = [const(F((-1) ** j, factorial(2 * j + 1))) for j in range(14)]
_COSC = [const(F((-1) ** j, factorial(2 * j))) for j in range(14)]
_SREM = 1.0 / factorial(29)
_CREM = 1.0 / factorial(28)


def sincos(x):
    """Rigorous (sin x, cos x) for an Iv x with |x| < 1e4."""
    k = np.rint(x.mid() / (PI_F / 2))
    y = x - PIO2 * k                            # k exact integer float
    m = np.maximum(y.mag(), 1e-300)
    assert np.all(m < 0.80)
    y2 = y.sqr()
    s = _SINC[13]
    c = _COSC[13]
    for j in range(12, -1, -1):
        s = s * y2 + _SINC[j]
        c = c * y2 + _COSC[j]
    s = s * y
    rs = up(m ** 29 * _SREM * 2)
    rc = up(m ** 28 * _CREM * 2)
    s = Iv(dn(s.lo - rs), up(s.hi + rs))
    c = Iv(dn(c.lo - rc), up(c.hi + rc))
    q = np.mod(k, 4).astype(int)
    sl = np.choose(q, [s.lo, c.lo, -s.hi, -c.hi])
    sh = np.choose(q, [s.hi, c.hi, -s.lo, -c.lo])
    cl = np.choose(q, [c.lo, -s.hi, -c.hi, s.lo])
    ch = np.choose(q, [c.hi, -s.lo, -c.lo, s.hi])
    return Iv(sl, sh), Iv(cl, ch)


_ATC = [const(F(2, 2 * j + 1)) for j in range(12)]


def _lnpt(v):
    m, e = np.frexp(v)                          # v = m 2^e exactly, m in [.5,1)
    small = m < 0.7071067811865476
    m = np.where(small, 2 * m, m)
    e = np.where(small, e - 1, e).astype(float)
    M = Iv(m)
    t = (M - 1.0) / (M + 1.0)
    t2 = t.sqr()
    s = _ATC[11]
    for j in range(10, -1, -1):
        s = s * t2 + _ATC[j]
    s = s * t
    tm = t.mag()
    r = up(2 * tm ** 25 / (25 * (1 - tm * tm)))
    return LN2 * e + Iv(dn(s.lo - r), up(s.hi + r))


def ln(x):
    assert np.all(x.lo > 0)
    return Iv(_lnpt(x.lo).lo, _lnpt(x.hi).hi)


# ---------------------------------------------------------------------------
# Bessel functions
XS = 12.0
KS = 42                                         # series terms (x < 12: q <= 36)
_HK = [F(0)]
for _k in range(1, KS + 3):
    _HK.append(_HK[-1] + F(1, _k))
_HKI = [const(h) for h in _HK]
_Y1C = [const(_HK[k] + _HK[k + 1]) for k in range(KS + 2)]


def jseries(x, N):
    """J_n(x), n=0..N, for Iv x (shape (B,), 0 < x < XS), full relative accuracy.
    Returns Iv of shape (N+1, B)."""
    h = x * 0.5
    q = h.sqr()
    nn = np.arange(N + 1, dtype=float)[:, None]
    # t0_n = h^n / n!
    lo = np.empty((N + 1,) + x.lo.shape)
    hi = np.empty_like(lo)
    t = Iv(np.ones_like(x.lo))
    for n in range(N + 1):
        if n > 0:
            t = t * h / float(n)
        lo[n], hi[n] = t.lo, t.hi
    t0 = Iv(lo, hi)
    term = t0
    S = t0
    for k in range(1, KS + 1):
        term = -(term * q) / (k * (k + nn))
        S = S + term
    term = term * q / ((KS + 1) * (KS + 1 + nn))
    r = up(2 * term.mag())
    return Iv(dn(S.lo - r), up(S.hi + r))


def _y01_series(x, J0, J1):
    h = x * 0.5
    q = h.sqr()
    L = ln(h)
    # Y0
    p = Iv(np.ones_like(x.lo))
    S = Iv(np.zeros_like(x.lo))
    for k in range(1, KS + 1):
        p = p * q / float(k * k)
        tk = p * _HKI[k]
        S = S + tk if k % 2 == 1 else S - tk
    p = p * q / float((KS + 1) ** 2)
    r = up(2 * (p * _HKI[KS + 1]).mag())
    S = Iv(dn(S.lo - r), up(S.hi + r))
    Y0 = (2.0 / PI) * ((L + GAMMA) * J0 + S)
    # Y1 = -2/(pi x) + (2/pi) ln(x/2) J1 - (x/(2 pi)) sum (c_k - 2 gamma) (-q)^k/(k!(k+1)!)
    w = Iv(np.ones_like(x.lo))
    S = (_Y1C[0] - GAMMA * 2.0) * w
    for k in range(1, KS + 1):
        w = -(w * q) / float(k * (k + 1))
        S = S + (_Y1C[k] - GAMMA * 2.0) * w
    w = w * q / float((KS + 1) * (KS + 2))
    r = up(2 * (w * (_Y1C[KS + 1] + 2.0)).mag())
    S = Iv(dn(S.lo - r), up(S.hi + r))
    Y1 = -(2.0 / (PI * x)) + (2.0 / PI) * L * J1 - (x / (PI * 2.0)) * S
    return Y0, Y1


def _ak(k, nu):
    p = F(1)
    for j in range(1, k + 1):
        p *= (4 * nu * nu - (2 * j - 1) ** 2)
    return p / (factorial(k) * 8 ** k)


KP = 14
_AP = {nu: [const((-1) ** k * _ak(2 * k, nu)) for k in range(KP)] for nu in (0, 1)}
_AQ = {nu: [const((-1) ** k * _ak(2 * k + 1, nu)) for k in range(KP)] for nu in (0, 1)}
_APR = {nu: 2 * float(abs(_ak(2 * KP, nu))) * (1 + 1e-12) for nu in (0, 1)}
_AQR = {nu: 2 * float(abs(_ak(2 * KP + 1, nu))) * (1 + 1e-12) for nu in (0, 1)}


def _j01y01_asym(x):
    ix = x.recip()
    ix2 = ix.sqr()
    s, c = sincos(x)
    pref = (PI * x).sqrt().recip()
    out = []
    xm = x.lo
    for nu in (0, 1):
        P = _AP[nu][KP - 1]
        Q = _AQ[nu][KP - 1]
        for k in range(KP - 2, -1, -1):
            P = P * ix2 + _AP[nu][k]
            Q = Q * ix2 + _AQ[nu][k]
        Q = Q * ix
        rp = up(_APR[nu] / xm ** (2 * KP) * (1 + 1e-12))
        rq = up(_AQR[nu] / xm ** (2 * KP + 1) * (1 + 1e-12))
        P = Iv(dn(P.lo - rp), up(P.hi + rp))
        Q = Iv(dn(Q.lo - rq), up(Q.hi + rq))
        out.append((P, Q))
    (P0, Q0), (P1, Q1) = out
    J0 = pref * (P0 * (c + s) - Q0 * (s - c))
    Y0 = pref * (P0 * (s - c) + Q0 * (c + s))
    J1 = pref * (P1 * (s - c) + Q1 * (s + c))
    Y1 = pref * (Q1 * (s - c) - P1 * (s + c))
    return J0, J1, Y0, Y1


def _cat(a, b, ma):
    lo = np.empty(ma.shape)
    hi = np.empty(ma.shape)
    lo[ma], hi[ma] = a.lo, a.hi
    lo[~ma], hi[~ma] = b.lo, b.hi
    return Iv(lo, hi)


def j01y01(x):
    """(J0, J1, Y0, Y1) for Iv x of shape (B,), x > 0."""
    ma = x.hi < XS
    mb = ~ma
    res = []
    if ma.any():
        xa = x[ma]
        Jz = jseries(xa, 1)
        J0a, J1a = Jz[0], Jz[1]
        Y0a, Y1a = _y01_series(xa, J0a, J1a)
        resa = (J0a, J1a, Y0a, Y1a)
    if mb.any():
        resb = _j01y01_asym(x[mb])
    if not mb.any():
        return resa
    if not ma.any():
        return resb
    return tuple(_cat(a, b, ma) for a, b in zip(resa, resb))


def bessel_all(x, N, jfull=False):
    """Iv arrays J, Y of shape (N+1, B) for Iv x of shape (B,).
    jfull=True requires x < XS and returns J_n from the series (relative accuracy)."""
    J0, J1, Y0, Y1 = j01y01(x)
    B = x.lo.shape[0]
    Ylo = np.empty((N + 1, B))
    Yhi = np.empty((N + 1, B))
    Jlo = np.empty((N + 1, B))
    Jhi = np.empty((N + 1, B))
    Ylo[0], Yhi[0], Ylo[1], Yhi[1] = Y0.lo, Y0.hi, Y1.lo, Y1.hi
    Jlo[0], Jhi[0], Jlo[1], Jhi[1] = J0.lo, J0.hi, J1.lo, J1.hi
    ix = x.recip()
    Ym, Yn = Y0, Y1
    Jm, Jn = J0, J1
    for n in range(1, N):
        f = ix * (2.0 * n)
        Ym, Yn = Yn, f * Yn - Ym
        Ylo[n + 1], Yhi[n + 1] = Yn.lo, Yn.hi
        if not jfull:
            Jm, Jn = Jn, f * Jn - Jm
            Jlo[n + 1], Jhi[n + 1] = Jn.lo, Jn.hi
    if jfull:
        J = jseries(x, N)
    else:
        J = Iv(Jlo, Jhi)
    return J, Iv(Ylo, Yhi)
