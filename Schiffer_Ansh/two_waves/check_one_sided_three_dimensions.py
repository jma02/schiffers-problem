"""Ball arithmetic for one-sided-two-waves-in-three-dimensions.md.

Requires python-flint. All frequency and angle ranges are enclosed.
"""
from flint import arb as R, acb as C, ctx
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec = 112
i = C(0, 1)
a, start, N = R(11)/4, R(144)/25, 24
J = range(N)
lam = [m*(m+1) for m in J]
tail = R("1e-7")
err = R(0, tail)
cerr = C(err, err)
edge = R(16)/5
rot = (i*R(9)/25).exp()
count = Counter()


def point(r):
    f = [-i/r, -i/r+1/(r*r)]
    for m in range(1, N):
        f.append(i*(2*m+1)*f[m]/r+f[m-1])
    return f


def radial(left, right):
    s = (left+right)/2
    d = (right-left)/2
    p = point(s)
    h, hp = [], []
    for m in J:
        f, fp = p[m], (m/s-i)*p[m]+i*p[m+1]
        A, B = 2+2/left, lam[m]/(left*left)+2/left
        assert 1-d*A-d*d*B > 0
        v = (abs(fp)+d*B*abs(f))/(1-d*A-d*d*B)
        df = R(0, d*v)
        dp = R(0, d*(A*v+B*(abs(f)+d*v)))
        h.append(f+C(df, df))
        hp.append(fp+C(dp, dp))
    return h, hp


def q(m):
    v = R(2*m+1)/2
    return -a.bessel_y(v)/a.bessel_j(v)


def check_spectrum():
    # Normalized regular radial series, order 5/2 at r=5.76.
    y = start**2/4
    assert y < 9
    for k in range(6):
        order = R(5)/2+k
        term = s = R(1)
        for n in range(1, 32):
            term *= -y/(n*(order+n))
            s += term
        assert s > 0
    assert R.pi() > a


check_spectrum()
qm = [q(m) for m in J]
assert a.bessel_y(R(N)-R(1)/2) < 0
assert a.bessel_y(R(N)+R(1)/2)/a.bessel_y(R(N)-R(1)/2) > N/a
factor = 1-a*a/(2*(2*N+3))
ratio = (R(2*N+3)/(2*N+1)*a*a/(2*factor)
         *((2+R(1)/N)/start+R(1)/N)**2*(R(N+1)/N)**4)
assert ratio < R(9)/10
assert (3+R(1)/N)/start+R(2)/N < 1
assert (2*N+1)/q(N)*N**4*(1+abs(point(start)[N]))**2/(1-ratio) < tail/20


def data(h, hp, eta):
    assert 0 < eta <= 4 and all(x+eta > 0 for x in qm)
    w = [(2*m+1)/(qm[m]+eta) for m in J]
    c = [(-eta-i)*w[m]*h[m]/2 for m in J]
    cp = [(-eta-i)*w[m]*hp[m]/2 for m in J]
    b = [w[m]*abs(h[m])**2 for m in J]
    K = (1+eta**2)/4*(sum(w)+err)
    V = sum(b)+err
    T = sum(lam[m]*b[m]/2 for m in J)+err
    assert V > 0 and T > 0
    H = sum(lam[m]**2*b[m] for m in J)+err-4*T*T/V
    M = (sum(w[m]*hp[m]*h[m].conjugate() for m in J)+cerr)/V
    F = sum(w[m]*abs(hp[m])**2 for m in J)+err-V*abs(M)**2
    D = ((1+eta**2)/4*T*(sum(w[m]*lam[m]/2 for m in J)+err)).sqrt()
    return c, cp, K, V, T, H, M, F, D


def poly(mu):
    # Legendre polynomials and their first two derivatives at the midpoint.
    x, d = mu.mid(), mu.rad()
    assert -1 <= x <= 1
    p, u, v = [R(1), x], [R(0), R(1)], [R(0), R(0)]
    for m in range(1, N-1):
        p.append(((2*m+1)*x*p[m]-m*p[m-1])/(m+1))
        u.append(u[m-1]+(2*m+1)*p[m])
        v.append(v[m-1]+(2*m+1)*u[m])
    for m in J:
        l = lam[m]
        p[m] += R(0, d*l/2)
        u[m] += R(0, d*l*(l-2)/8)
        v[m] += R(0, d*l*(l-2)*(l-6)/48)
    return p, u, v


def test(r, lo, hi, cap, pack, depth=0):
    c, cp, K, V, T, H, M, F, D = pack
    if cap:
        y = lo.union(hi)
        mu = 1-y/(r*r)
        phase = (-i*y/r).exp()
    else:
        mu = lo.union(hi)
        phase = (i*r*(mu-1)).exp()
    p, u, v = poly(mu)
    first = i*r*phase+sum(c[m]*u[m] for m in J)+cerr
    if cap:
        assert mu > 0
        second = -r*r*phase+sum(c[m]*v[m] for m in J)+cerr
        margin = D/(1-edge/(r*r))
        if ((-i*rot*first).real > margin and
                (-i*rot*(first-(1-mu*mu)/mu*second)).real > margin):
            count["forward derivative"] += 1
            return
    else:
        if mu > 1-edge/(r*r):
            count["inside cap"] += 1
            return
        off = sum(c[m]*p[m] for m in J)+cerr
        z = phase+off
        if abs(off)+(K*V).sqrt() < 1:
            count["value"] += 1
            return
        slack = K-abs(z)**2/V-(1-mu*mu)*abs(first)**2/T
        if slack < 0:
            count["value and tangent"] += 1
            return
        if mu < 0:
            zz = ((-2*i*r*mu-r*r*(1-mu*mu))*phase
                  -sum(lam[m]*c[m]*p[m] for m in J)+cerr)
            zr = i*(mu-1)*phase+sum(cp[m]*p[m] for m in J)+cerr
            up = (phase.conjugate()*(zz+2*T*z/V)).imag
            down = (phase.conjugate()*(zr-M*z)).imag
            if (up > (slack.upper()*H.upper().max(0)).sqrt()
                    and down < -(slack.upper()*F.upper().max(0)).sqrt()):
                count["curvature"] += 1
                return
    if depth == 17:
        raise AssertionError((r, cap, mu, first, margin if cap else slack))
    mid = (lo+hi)/2
    test(r, lo, mid, cap, pack, depth+1)
    test(r, mid, hi, cap, pack, depth+1)


def block(left, right):
    h, hp = radial(left, right)
    r = left.union(right)
    test(r, R(-1), R(1), False, data(h, hp, R(7)/2))
    test(r, R(0), edge, True, data(h, hp, R(5)/2))


if __name__ == "__main__":
    _, _, K, V, *_ = data(*radial(R(16), R(16)), R(4))
    assert 4*K*V < 1
    print("Tails, spectral counts, and large radii passed")
    for a0, b0, step in [(5760, 6000, 5), (6000, 8000, 20), (8000, 16000, 50)]:
        for j in range(a0, b0, step):
            block(R(j)/1000, R(j+step)/1000)
    print("All interval tests passed", dict(count))
