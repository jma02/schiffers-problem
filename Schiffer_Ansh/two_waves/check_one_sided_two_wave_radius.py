"""Outward-rounded verification for one-sided-two-wave-radius.md.

Run with python-flint. No floating point comparisons or sampling.
The dimensionless radial endpoints are integer hundredths.
"""
from flint import arb as R, acb as C, ctx
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec = 112
a, r0, N = R(9)/4, R(319)/50, 16
i = C(0, 1)
orders = range(N)
tail = R("1e-8")
err = R(0, tail)
cerr = C(err, err)
count = Counter()


def ball(x, y):
    # All endpoints are themselves enclosed even in decimal divisions.
    return x.union(y)


def point_h(r):
    return [i**m * C(r.bessel_j(m), r.bessel_y(m)) * (-i*r).exp()
            for m in range(N+1)]


def radial(lo, hi):
    # Enclose exp(-ir) i^m H_m(r) and its derivative on a radius interval.
    x, d, left = R(lo+hi)/200, R(hi-lo)/200, R(lo)/100
    p = point_h(x)
    h, hp = [], []
    for m in orders:
        f, fp = p[m], (m/x-i)*p[m]+i*p[m+1]
        A = 2+1/left
        B = m*m/(left*left)+1/left
        assert 1-d*A-d*d*B > 0
        bound = (abs(fp)+d*B*abs(f))/(1-d*A-d*d*B)
        df = R(0, d*bound)
        dp = R(0, d*(A*bound+B*(abs(f)+d*bound)))
        h.append(f+C(df, df))
        hp.append(fp+C(dp, dp))
    return h, hp


def q(m):
    return -a.bessel_y(m)/a.bessel_j(m)


# The proof propagates this lower bound for -Y_(m+1)/(-Y_m).
assert -a.bessel_y(N-1) > 0
assert a.bessel_y(N)/a.bessel_y(N-1) > (N-1)/a
factor = 1-a*a/(4*(N+1))
ratio = (a*a/(2*factor))*(2/r0+R(1)/N)**2 * (R(N+1)/N)**4
assert ratio < R(3)/5
assert 3/r0+R(2)/N < 1
assert 2/q(N)*N**4*(1+abs(point_h(r0)[N]))**2/(1-ratio) < tail/30
assert a.bessel_j(0) > 0 and a.bessel_j(1) > 0
qm = [q(m) for m in orders]


def weights(eta):
    assert 0 < eta < 25
    assert all(v+eta > 0 for v in qm)
    return [(1 if m == 0 else 2)/(qm[m]+eta) for m in orders]


def sums(h, w, eta):
    b = [w[m]*abs(h[m])**2 for m in orders]
    V = sum(b)+err
    T = sum(m*m*b[m] for m in orders)+err
    K = (1+eta*eta)/4*(sum(w)+err)
    assert V > 0 and T > 0 and K > 0
    return V, T, K


def initial_tests():
    h = point_h(r0)
    eta = R(10)
    w = weights(eta)
    V, T, K = sums(h, w, eta)
    assert 4*K*T < R("5.3")**2
    assert (7/r0).sin()*r0 > R("5.3") and 7/r0 < R.pi()/2
    # For the forward pair in the long range, use |sinc| <= 1.
    eta = R(32)/5
    w = weights(eta)
    V, T, K = sums(h, w, eta)
    assert (1+eta**2)*T*(sum(w[m]*m*m for m in orders)+err) < 9**2
    assert 14*(R(6)/14).sin() > R("5.3")
    assert 14*(R(6)/14).cos()*(R(6)/14).sinc()*(R(9)/14).cos() > 9
    eta = R(18)
    V, T, K = sums(point_h(R(42)), weights(eta), eta)
    assert 4*K*V < 1
    print("Tails and long-range inequalities passed")


def data(h, hp, eta):
    w = weights(eta)
    V, T, K = sums(h, w, eta)
    c = [(-eta-i)/2*w[m]*h[m] for m in orders]
    cp = [(-eta-i)/2*w[m]*hp[m] for m in orders]
    second = sum(w[m]*m**4*abs(h[m])**2 for m in orders)+err-T*T/V
    proj = (sum(w[m]*hp[m]*h[m].conjugate() for m in orders)+cerr)/V
    radial_var = sum(w[m]*abs(hp[m])**2 for m in orders)+err-V*abs(proj)**2
    return w, c, cp, V, T, K, second, proj, radial_var


def angular(r, lo, hi, side, pack, depth=0):
    # The scaled angular distance runs from 0 to 7.
    x = ball(lo, hi)/r
    ct, st = side*x.cos(), side*x.sin()
    phase = (i*r*(ct-1)).exp()
    cs = [side**m*(m*x).cos() for m in orders]
    sn = [side**m*(m*x).sin() for m in orders]
    w, c, cp, V, T, K, second, proj, radial_var = pack
    off = sum(c[m]*cs[m] for m in orders)+cerr
    if abs(off)+(K*V).sqrt() < 1:
        count["value"] += 1
        return
    z = phase+off
    tang = -i*r*st*phase-sum(m*c[m]*sn[m] for m in orders)+cerr
    slack = K-abs(z)**2/V-abs(tang)**2/T
    if slack < 0:
        count["value and tangent"] += 1
        return
    if side == -1:
        zz = (-i*r*ct-r*r*st*st)*phase-sum(m*m*c[m]*cs[m] for m in orders)+cerr
        zr = i*(ct-1)*phase+sum(cp[m]*cs[m] for m in orders)+cerr
        up = (phase.conjugate()*(zz+(T/V)*z)).imag
        down = (phase.conjugate()*(zr-proj*z)).imag
        if (up > (slack.upper().max(0)*second.upper().max(0)).sqrt()
                and down < -(slack.upper().max(0)*radial_var.upper().max(0)).sqrt()):
            count["curvature"] += 1
            return
    if depth >= 11:
        raise AssertionError(("single", side, r, x, slack))
    mid = (lo+hi)/2
    angular(r, lo, mid, side, pack, depth+1)
    angular(r, mid, hi, side, pack, depth+1)


def pair(r, x, y, t, pack, depth=0):
    if x+y >= 4:
        return
    w, c, T, eta = pack
    u, v = ball(x, x+t)/r, ball(y, y+t)/r
    sinc = [(m*v).sinc() for m in orders]
    cap = ((1+eta*eta)/4*T*(sum(w[m]*(m*sinc[m])**2 for m in orders)+err)).upper().sqrt()
    cu, cv = u.cos(), v.cos()
    angle = r*u.sin()*v.sin()
    # Real part after centering at the average of the two phases.
    plane = r*cu*v.sinc()*angle.cos()
    p = (i*r*(1-cu*cv)).exp()
    val = sum(m*m*c[m]*(m*u).cos()*sinc[m] for m in orders)+cerr
    if plane+(-i*p*val).real > cap:
        count["two angles"] += 1
        return
    if depth >= 10:
        raise AssertionError(("pair", r, u, v, plane, (-i*p*val).real, cap))
    for a0 in [x, x+t/2]:
        for b0 in [y, y+t/2]:
            pair(r, a0, b0, t/2, pack, depth+1)


def block(lo, hi):
    h, hp = radial(lo, hi)
    r = ball(R(lo)/100, R(hi)/100)
    back = data(h, hp, R(16))
    angular(r, R(0), R(7), -1, back)
    if lo < 1400:
        angular(r, R(4), R(7), 1, data(h, hp, R(10)))
        eta = R(32)/5
        w, c, _, _, T, *_ = data(h, hp, eta)
        pair(r, R(0), R(0), R(4), (w, c, T, eta))


if __name__ == "__main__":
    initial_tests()
    for lo in range(638, 1400, 2):
        block(lo, lo+2)
    for lo in range(1400, 4200, 10):
        block(lo, lo+10)
    print("All intervals passed", dict(count))
