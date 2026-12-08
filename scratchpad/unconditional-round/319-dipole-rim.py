"""Exact rational disk rim-work certificate for k=1 and true radius 11/5.

Run: python3 -IB scratchpad/unconditional-round/319-dipole-rim.py
Add --guard in the repository's NumPy environment to check the full exterior.

Write H=J+iY, L(z)=X Re(z)+Yclock Im(z) and w_0=1, w_m=2 (m>0).
At order m suppress the order index and put A=J(b)Y(a)-J(a)Y(b).
The native soft-disk rim mode and its excess over the ball's regular DtN
mode are respectively

    f = i^(m+1) A/H(a),
    g-d_m f = -i^(m+1) 2 J(a)/(pi H(a) J(b)).

The second formula is the Wronskian, DLMF 10.5.3. Thus the desired real
quadratic form is the sum of -w_m(2/pi) A J(a)/J(b) L(i^(m+1)/H(a))^2.
The clocks printed below are unnormalized; divide work by X^2+Yclock^2
for a unit clock. Boundary integrals using unnormalized angle add 2*pi.
"""

from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path

trace = run_path(str(Path(__file__).with_name("162-trace.py")))
from disk_equator import EULER, I, PI, ln_bounds
from quantitative_m2_cert import verify_constants

A = F(11, 5)
N = 12


def rim_bessels(x):
    """J_m through N and Y_0,Y_1 from the power series, then Y recurrence."""
    assert 2 <= x < 6
    # 162's 30-term J formula is valid here also: after term 30 the
    # absolute-term ratio is x^2/[4(s+1)(m+s+1)] < 1.
    j = [I(*trace["j_interval"](m, x)) for m in range(N + 1)]
    z = x*x/4
    term, harmonic, series, derivative = F(1), F(0), F(0), F(0)
    for s in range(1, 31):
        term *= -z / (s*s)
        harmonic += F(1, s)
        series += harmonic * term
        derivative += s * harmonic * term
    # S = sum_s H_s (-z)^s/(s!)^2, R = z dS/dz. Both alternate;
    # from index 30 the harmonic and index factors each grow by < 2.
    assert 4*z < 31**2
    next_term = -term * z / 31**2 * (harmonic + F(1, 31))
    s_box = I(min(series, series + next_term), max(series, series + next_term))
    d_box = I(min(derivative, derivative + 31*next_term),
              max(derivative, derivative + 31*next_term))
    log_gamma = I(*ln_bounds(x/2)) + I(*EULER)
    factor = I(2) / I(*PI)
    # DLMF 10.8.2 and Y_1 = -Y_0'.
    y = [factor * (log_gamma*j[0] - s_box),
         factor * (log_gamma*j[1] - j[0]/x + (2/x)*d_box)]
    for m in range(1, N):
        y.append((2*m/x)*y[m] - y[m-1])
    return j, y


def finite_sums(clock, ja, ya, jb, yb):
    x, y = clock
    work, f_squared, s_squared = I(0), I(0), I(0)
    for m in range(N + 1):
        assert jb[m].lo > 0 or jb[m].hi < 0
        ratio = ja[m]/jb[m] if jb[m].lo > 0 else -ja[m]/(-jb[m])
        inv_den = ja[m].sq() + ya[m].sq()
        re, im = ja[m]/inv_den, -ya[m]/inv_den
        for _ in range((m+1) % 4):
            re, im = -im, re
        cross = jb[m]*ya[m] - ja[m]*yb[m]
        weight = 1 if m == 0 else 2
        projected = x*re+y*im
        excess = -(I(2)/I(*PI))*ratio*projected
        pressure = cross*projected
        work += weight*pressure*excess
        f_squared += weight*pressure.sq()
        s_squared += weight*excess.sq()
    return work, f_squared, s_squared


def absolute_tail(b, clock, ya, yb):
    # At each argument both |Y| sequences increase from N onward by
    # |Y_{m+1}| >= (2m/r-1)|Y_m|, keeping Y negative. In addition
    # |Y_{m+1}(b)| <= (2m/b)|Y_m(b)| <= (2m/a-1)|Y_m(a)|
    # whenever |Y_m(b)|<=|Y_m(a)|. The base tests start this induction.
    for values in (ya, yb):
        assert values[N].hi < values[N-1].lo and values[N-1].hi < 0
    assert 2*N/b > 2 and 2*N*(1/A-1/b) > 1
    assert -yb[N].lo < -ya[N].hi
    first = N + 1
    # Alternating J envelopes give 0<J_m(a)/J_m(b)<=1 for m>=first.
    assert (A/b)**first < 1 - b*b/(4*(first+1))
    # Cauchy-Schwarz gives |L(i^(m+1)/H(a))|^2 <= |clock|^2/|H(a)|^2.
    # |cross/J_m(b)| <= 2 |Y_m(a)| by the preceding two comparisons.
    # Now sum J_m(a) <= (a/2)^m/m! using a geometric majorant.
    x, y = clock
    leading = (A/2)**first / factorial(first)
    return 8*(x*x+y*y)*leading / (PI[0]*(-ya[N].hi)*(1-A/(2*(first+1))))


def verify(b, clock, target_lo, target_hi):
    rows = trace["bessel_rows"](A, N)
    ja = [I(*j) for j, _ in rows]
    ya = [I(*y) for _, y in rows]
    jb, yb = rim_bessels(b)
    # For n>=6 the first two terms of the alternating series give J_n>0
    # throughout (0,b]. Then (J_n/r^n)'=-J_{n+1}/r^n and the endpoint
    # signs propagate positivity from order 5 down to order 2. J_1/r
    # decreases through zero once; J_0 decreases and then increases to
    # a still negative value. Thus exactly 1+2 disk modes lie below one.
    assert b*b < 4*7
    assert all(jb[m].lo > 0 for m in range(2, 6))
    assert jb[0].hi < 0 and jb[1].hi < 0
    part, f_squared, s_squared = finite_sums(clock, ja, ya, jb, yb)
    tail = absolute_tail(b, clock, ya, yb)
    assert part.lo-tail > F(target_lo) and part.hi+tail < F(target_hi) < 0
    print(f"b={b}, clock={clock}: {target_lo} < work < {target_hi}")
    if b == F("5.11308") and clock == (18, 23):
        # Parseval for dtheta/(2*pi). The comparisons proved in absolute_tail
        # give |f_m| <= 2 J_m(b), |s_m| <= 2/(pi |Y_m(a)|) for m > N.
        # |Y_m(a)| grows by at least q per order, starting at m=N.
        # A projection onto the unnormalized real clock costs at most |clock|.
        first = N + 1
        q = 2*N/A-1
        weight = 2*sum(v*v for v in clock)
        jf = (b/2)**first / factorial(first)
        f_upper = f_squared.hi + 4*weight*jf**2/(1-(b/(2*(first+1)))**2)
        s_upper = s_squared.hi + 4*weight/(PI[0]**2*ya[N].hi**2*(q*q-1))
        assert f_upper < 20**2 and s_upper < 61**2
        assert 2*PI[1]*b*f_upper < 112**2 and 2*PI[1]*b*s_upper < 345**2
        print("Full projected rim L2 norms < 20, 61 for dtheta/(2*pi),"
              " and < 112, 345 for ds=b*dtheta.")
    return tail


def exterior_guard():
    """167's polar-box test with a positive-width radius bin enclosing 11/5."""
    import numpy as np
    import soft_disk_cert as disk
    from soft_disk_cert_ia import dn

    assert disk.N == 20 and F(disk.THMAX) > PI[1]
    z, hz = 2253/1024, 1/1024
    left, right, far = 23/8, 30, 32
    threshold = 1/32
    # The independent radial coordinate of eval_boxes is s=r-z.
    assert F(z-hz) < A < F(z+hz)
    assert F(z+hz)+left < F("5.11") and F(z-hz)+right > far
    assert disk.ZLO < z-hz < z+hz < disk.ZHI
    assert disk.far_bound(z-hz, z+hz, np.array([far]))[0] < dn(1-threshold)

    # As in 167-exterior_margin, the dyadic grid/bisections cover the full
    # angular half-circle; cosine symmetry covers its reflection. Keep hz
    # fixed throughout and bisect using the radial and angular contributions.
    se = np.linspace(left, right, 17)
    te = np.linspace(0, disk.THMAX, 33)
    sc, tc = np.meshgrid((se[1:]+se[:-1])/2, (te[1:]+te[:-1])/2)
    sc, tc = sc.ravel(), tc.ravel()
    hs, ht = np.full_like(sc, (se[1]-se[0])/2), np.full_like(tc, te[1]/2)
    count = 0
    # Thirty bisections leave all coordinates exactly representable: the
    # initial midpoints have dyadic denominator at most 2^16 and |s| <= 30.
    for _ in range(30):
        _, parts, margin, _, _, _ = disk.eval_boxes(
            np.full_like(sc, z), np.full_like(sc, hz), sc, hs, tc, ht,
            force_value=True)
        count += len(sc)
        keep = ~(dn(margin) > threshold)
        if not keep.any():
            print(f"Disk 11/5 pressure exceeds 1/32 on r >= 5.11 ({count} boxes).")
            return
        sc, hs, tc, ht = (arr[keep] for arr in (sc, hs, tc, ht))
        radial = parts[0, keep] >= parts[1, keep]
        hs = np.where(radial, hs/2, hs)
        ht = np.where(radial, ht, ht/2)
        sc = np.concatenate((sc-radial*hs, sc+radial*hs))
        tc = np.concatenate((tc-(~radial)*ht, tc+(~radial)*ht))
        hs, ht = np.tile(hs, 2), np.tile(ht, 2)
        assert len(sc) < 200000
    raise AssertionError("Uncertified guard boxes remain")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--guard", action="store_true", help="also check exterior modulus using NumPy")
    args = parser.parse_args()
    verify_constants()
    tail1 = verify(F("5.102"), (4, 5), "-0.3799351", "-0.3799348")
    tail2 = verify(F("5.11308"), (18, 23), "-0.0008934", "-0.0008931")
    assert max(tail1, tail2) < F(1, 10**11)
    print("Both disks have exactly three modes below one.")
    print("Both absolute tails are below 10^-11 (all orders above 12).")
    if args.guard:
        exterior_guard()
