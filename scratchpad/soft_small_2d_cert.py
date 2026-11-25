"""Exact rational certificate of the explicit threshold kR <= 2/25 (soft-small-2d.md).

Evaluates the bound Sigma(t; tau, P) of soft_small_2d.py at t = 2/25, tau = 47/100,
P = 19/5 in outward-rounded rational interval arithmetic and asserts Sigma < 1,
theta < 1, P < j_{1,1}.  |H_n(P)| for n <= 8 comes from the rational Hankel
enclosures of disk_exterior.py.  Orders n >= 9 are bounded by a geometric tail
using |H_{n+1}(P)| <= (2n/P + 1)|H_n(P)|.
Run: python3 -I scratchpad/soft_small_2d_cert.py
"""
import sys
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from disk_equator import I, PI, EULER, ln_bounds, usqrt, SCALE  # noqa: E402
from disk_exterior import hankel_box  # noqa: E402


def lsqrt(q):
    q = max(q, F(0))
    return F(isqrt(int(q*SCALE**2)), SCALE)


def isq(x):
    return I(lsqrt(x.lo), usqrt(x.hi))


def iexp(x):
    """exp of a rational interval with |x| <= 2, by Taylor series with remainder."""
    def ex(q):
        s, term = F(0), F(1)
        for j in range(40):
            s += term
            term *= q/(j+1)
        return s, s + 2*abs(term)
    return I(ex(x.lo)[0], ex(x.hi)[1])


def iln(x):
    """ln of a positive rational interval."""
    def lo(q):
        return ln_bounds(q)[0] if q >= 1 else -ln_bounds(1/q)[1]
    def hi(q):
        return ln_bounds(q)[1] if q >= 1 else -ln_bounds(1/q)[0]
    return I(lo(x.lo), hi(x.hi))


def certify(t=F(2, 25), tau=F(47, 100), P=F(19, 5)):
    pi = I(*PI)
    gam = I(*EULER)
    J11_LO = F(38317, 10000)
    assert P < J11_LO
    T = I(t)*iexp(I(tau))
    assert (2*T).hi <= F(1, 2)
    logC = iln(I(2)) - gam                     # log(2 e^{-gamma})
    logCT = logC - iln(T)                      # log(C/T)
    logC2T = logC - iln(2*T)
    Lam = logC - iln(I(t))                     # lower bound of log(rho0/cap), cap <= R
    assert Lam.lo > 0
    g = 2*pi/I(tau)
    sg = isq(g)
    spi = isq(pi)
    ell0 = (2*T)*(2*T)/4*((logC2T + 1)/(2*pi) + F(1, 4))
    lam1 = (2*T)*((logC2T + F(3, 2))/(4*pi) + F(1, 8))
    a0 = I(F(7, 4))/(2*pi) + F(1, 8)
    schur = pi*T*T*a0 + T*T/4*(logCT + F(1, 2))
    a = ell0*sg + lam1*spi*T
    s0 = isq(a*a + 2*pi*ell0*ell0/Lam)
    s1 = \
        isq((spi*T*lam1*sg + schur)*(spi*T*lam1*sg + schur) + (spi*T*lam1)*(spi*T*lam1)*2*pi/Lam)
    theta = isq((sg*s0 + s1)*(sg*s0 + s1) + 2*pi/Lam*s0*s0)
    assert theta.hi < 1
    NI = isq(g + pi*T*T + 2*pi/Lam)
    M = NI/(1 - theta)
    Q = 2*pi*(1 + s0*M)/isq(Lam*Lam + pi*pi/4)
    gr0 = sg*T*T/4 + spi*T*T/2
    N0 = isq(gr0*gr0 + 2*pi/Lam*(I(t)*t/4)*(I(t)*t/4))
    b0 = (Q + M*N0)/4
    Jp, Yp = hankel_box(P, P)
    Hmag = [usqrt(Jp[n].mag()**2 + Yp[n].mag()**2) for n in range(9)]
    total = b0.hi*Hmag[0]
    for n in range(1, 9):
        Tn = I(1)
        for _ in range(n):
            Tn = Tn*(T/2)
        Tm = I(1)
        for _ in range(n-1):
            Tm = Tm*(T/2)
        grn = sg*Tn*F(1, factorial(n)) + spi*T*Tm*F(1, factorial(n-1))
        supn = (F(t)/2)**n/factorial(n)
        Nn = isq(grn*grn + 2*pi/Lam*supn*supn)
        bn = M*Nn/4
        total += 2*bn.hi*Hmag[n]
    # tail n >= 9: term_n = 2 b_n |H_n| with b_n <= (M/4)(sqrt g + sqrt(pi) T n + small) (T/2)^{n-1}/(n-1)! ;
    # ratio term_{n+1}/term_n <= (T/2)/n * (2n/P + 1) * (n+1)/n <= 1/4 for n >= 9 here.
    Th = T.hi
    ratio = (Th/2)/9*(F(2*9)/P + 1)*F(10, 9)
    assert ratio < F(1, 4)
    n = 9
    Hn = Hmag[8]*(F(2*8)/P + 1)
    Tm9 = (Th/2)**(n-1)/factorial(n-1)
    b9 = M.hi/4*(sg.hi*(Th/2)/n + spi.hi*Th + 1)*Tm9
    tail = 2*b9*Hn/(1 - ratio)
    total += tail
    return total, theta.hi, M.hi, Lam.lo, tail


if __name__ == "__main__":
    total, th, M, Lam, tail = certify()
    print("2D soft small-obstacle certificate at kR = 2/25, tau = 47/100, k rho = 19/5 < j_{1,1}:")
    print(f"  theta <= {float(th):.6f},  M <= {float(M):.6f},  Lambda >= {float(Lam):.6f}")
    print(f"  sum_n |beta_n||H_n(k rho)| <= {float(total):.6f}   (orders >= 9: {float(tail):.2e})")
    assert total < 1
    print("  CERTIFIED: sup_{|x| >= rho} |u^s| < 1")
