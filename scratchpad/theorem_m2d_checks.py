"""Sanity checks for theorem-m2d.md (2D Theorem M via Bessel Ax-Schanuel).

Run:  python -I theorem_m2d_checks.py   (needs mpmath, numpy, sympy)

T1  H_n = p_n(1/x) H_0 + q_n(1/x) H_1 (Lommel reduction), n in [-6, 6], complex x.
T2  U* (sigma-conjugate, built from H^(2), conjugated coefficients, eta in place of
    zeta) equals conj(U) at real points; e^{+-i theta} = (zeta-zeta_c)/r, (eta-eta_c)/r.
T3  det W = -4i/(pi x) for W = [[H0^(1), H0^(2)], [-H1^(1), -H1^(2)]].
T4  Exceptional case (B): a mirror pair M(x) - M(Rx) cancels exactly on the bisector.
T5  Symbolic check of the 'two relations' lemma (sympy).
T6  No low-degree polynomial relation among t, r, e^{it}, H0(r), H1(r) on a line arc
    (smallest singular value), with a positive control (Wronskian relation).
T7  Caveat: least-squares fits of two-centre sums nearly vanish on an arc.
"""
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 40
k = 1


def H1(n, x):
    return mp.hankel1(n, x)


def H2(n, x):
    return mp.hankel2(n, x)


# ---------------------------------------------------------------- T1
def lommel(n):
    """Return (p, q) polynomials in s=1/x with H_n = p(s) H_0 + q(s) H_1, n >= 0."""
    s = sp.symbols('s')
    P = [(sp.Integer(1), sp.Integer(0)), (sp.Integer(0), sp.Integer(1))]
    for m in range(1, n):
        # H_{m+1} = (2m/x) H_m - H_{m-1}
        P.append((sp.expand(2 * m * s * P[m][0] - P[m - 1][0]),
                  sp.expand(2 * m * s * P[m][1] - P[m - 1][1])))
    return s, P[n]


def t1():
    err = 0
    for x in [mp.mpc(2.3, 0.4), mp.mpc(0.7, -0.2), mp.mpf(5.1)]:
        for n in range(-6, 7):
            s, (p, q) = lommel(abs(n))
            sign = (-1) ** n if n < 0 else 1
            val = sign * (complex(p.subs(s, 1 / complex(x))) * H1(0, x)
                          + complex(q.subs(s, 1 / complex(x))) * H1(1, x))
            err = max(err, abs(val - H1(n, x)) / abs(H1(n, x)))
    print(f"T1 Lommel reduction, max rel err = {float(err):.2e}")


# ---------------------------------------------------------------- T2
rng = np.random.default_rng(1)
centres = [(0.3, -0.2), (-1.1, 0.8)]
N = 3
coef = {(j, n): complex(*rng.normal(size=2)) for j in range(2) for n in range(-N, N + 1)}
alpha = 0.4
dvec = (np.cos(alpha), np.sin(alpha))


def U(z1, z2):
    """Holomorphic U at (z1,z2) in C^2 (principal branch near real points)."""
    zeta, eta = z1 + 1j * z2, z1 - 1j * z2
    out = mp.exp(1j * k * (z1 * dvec[0] + z2 * dvec[1]))
    for j, (a, b) in enumerate(centres):
        zc, ec = zeta - (a + 1j * b), eta - (a - 1j * b)
        r = mp.sqrt(zc * ec)
        for n in range(-N, N + 1):
            w = (zc / r) ** n if n >= 0 else (ec / r) ** (-n)
            out += coef[(j, n)] * H1(n, k * r) * w
    return out


def Ustar(z1, z2):
    zeta, eta = z1 + 1j * z2, z1 - 1j * z2
    out = mp.exp(-1j * k * (z1 * dvec[0] + z2 * dvec[1]))
    for j, (a, b) in enumerate(centres):
        zc, ec = zeta - (a + 1j * b), eta - (a - 1j * b)
        r = mp.sqrt(zc * ec)
        for n in range(-N, N + 1):
            w = (ec / r) ** n if n >= 0 else (zc / r) ** (-n)   # e^{-in theta}
            out += np.conj(coef[(j, n)]) * H2(n, k * r) * w
    return out


def t2():
    err_real, err_sigma = 0, 0
    for _ in range(5):
        x1, x2 = rng.uniform(1.5, 3, size=2)
        err_real = max(err_real, abs(Ustar(x1, x2) - mp.conj(U(x1, x2))))
        z1 = mp.mpc(x1, 0.05 * rng.normal())
        z2 = mp.mpc(x2, 0.05 * rng.normal())
        # sigma-conjugate: U*(z) = conj(U(conj z)) for complex z near the real plane
        err_sigma = max(err_sigma, abs(Ustar(z1, z2) - mp.conj(U(mp.conj(z1), mp.conj(z2)))))
    print(f"T2 U* = conj U on R^2: {float(err_real):.2e};  U*(z) = conj U(conj z): {float(err_sigma):.2e}")


# ---------------------------------------------------------------- T3
def t3():
    err = 0
    for x in [mp.mpc(1.3, 0.2), mp.mpf(4.0), mp.mpc(0.4, -0.3)]:
        det = H1(0, x) * (-H2(1, x)) - H2(0, x) * (-H1(1, x))
        err = max(err, abs(det - (-4j / (mp.pi * x))))
    print(f"T3 det W + 4i/(pi x), max = {float(err):.2e}")


# ---------------------------------------------------------------- T4
def t4():
    # line x2 = 0 is the bisector of c and Rc, R(x1,x2) = (x1,-x2)
    c = (0.4, 0.9)
    b = {n: complex(*rng.normal(size=2)) for n in range(-2, 3)}

    def M(x1, x2, cc):
        zc = complex(x1 - cc[0], x2 - cc[1])
        r, th = abs(zc), np.angle(zc)
        return sum(b[n] * H1(n, k * r) * mp.exp(1j * n * th) for n in b)

    def Mmirror(x1, x2):  # -M(R x): the mirror image source at Rc
        return -M(x1, -x2, c)

    err, off = 0, 0
    for x1 in np.linspace(-2, 3, 7):
        err = max(err, abs(M(x1, 0, c) + Mmirror(x1, 0)))
        off = max(off, abs(M(x1, 0.5, c) + Mmirror(x1, 0.5)))
    print(f"T4 mirror pair on bisector: |M - M o R| = {float(err):.1e} (off the line: {float(off):.2f})")


# ---------------------------------------------------------------- T5
def t5():
    lam, mu = sp.symbols('lambda mu')
    A, B, As, Bs, R, Rs = sp.symbols('A B As Bs R Rs')
    u1, u2, v1, v2 = sp.symbols('u1 u2 v1 v2')
    L = lambda w1, w2: A * w1 - B * w2
    Ls = lambda w1, w2: As * w1 - Bs * w2
    # columns (lam u, v/lam) keep det fixed
    expr = sp.expand((L(lam * u1, lam * u2) + R) * (Ls(v1 / lam, v2 / lam) + Rs) - 1)
    c_plus = sp.factor(expr.coeff(lam, 1))
    c_minus = sp.factor(expr.coeff(lam, -1))
    # with R=Rs=0, shear v -> v + mu u keeps det fixed
    expr2 = sp.expand(L(u1, u2) * Ls(v1 + mu * u1, v2 + mu * u2) - 1)
    c_mu = sp.factor(expr2.coeff(mu, 1))
    print("T5 lambda^1 coeff:", c_plus, "| lambda^-1 coeff:", c_minus, "| mu^1 coeff:", c_mu)


# ---------------------------------------------------------------- T6
def relation_test(cols, pts, label):
    Mx = mp.matrix(len(pts), len(cols))
    for i, t in enumerate(pts):
        r = mp.sqrt(t * t + mp.mpf('0.49'))
        vals = dict(t=t, r=r, e=mp.exp(1j * t), a=H1(0, r), b=H1(1, r),
                    c=H2(0, r), d=H2(1, r))
        for j, mono in enumerate(cols):
            v = mp.mpf(1)
            for sym, p in mono:
                v *= vals[sym] ** p
            Mx[i, j] = v
    # column-normalize
    for j in range(Mx.cols):
        nrm = mp.sqrt(sum(abs(Mx[i, j]) ** 2 for i in range(Mx.rows)))
        for i in range(Mx.rows):
            Mx[i, j] /= nrm
    S = mp.svd_c(Mx, compute_uv=False)
    smin = min(S)
    print(f"T6 {label}: {Mx.rows}x{Mx.cols}, sigma_min/sigma_max = {float(smin / max(S)):.2e}")


def t6(dps=60):
    # A genuine relation gives sigma_min ~ 10^-dps; ill-conditioning without a
    # relation gives a sigma_min that does not move when dps is raised.
    mp.mp.dps = dps
    print(f"   (dps = {dps})")
    # long real range: on a short interval any few analytic columns are numerically
    # dependent to working precision (the least-squares caveat), so spread the points
    pts = [mp.mpf(1) + mp.mpf(39) * i / 199 for i in range(200)]
    # monomials t^a r^b e^c H0^p H1^q, a<=2, b<=1, c<=1, p+q<=2
    cols = []
    for a in range(3):
        for bb in range(2):
            for c in range(2):
                for p in range(3):
                    for q in range(3 - p):
                        cols.append([('t', a), ('r', bb), ('e', c), ('a', p), ('b', q)])
    relation_test(cols, pts, "t,r,e,H0,H1 (expect no relation)")
    # positive control: r*(H0^1 H1^2 - H0^2 H1^1) = const is a relation
    cols2 = []
    for bb in range(2):
        for mono in [[], [('a', 1), ('d', 1)], [('c', 1), ('b', 1)], [('a', 1), ('c', 1)],
                     [('b', 1), ('d', 1)], [('a', 2)], [('c', 2)]]:
            cols2.append([('r', bb)] + mono)
    relation_test(cols2, pts, "control with Wronskian (expect relation)")
    mp.mp.dps = 40


# ---------------------------------------------------------------- T7
def t7():
    mp.mp.dps = 20
    ts = np.linspace(-1, 1, 120)
    arc = [(2.0 + 0.3 * np.sin(1.7 * t), 1.5 * t) for t in ts]       # analytic arc
    cs = [(0.0, 0.3), (0.2, -0.6)]
    d = (1.0, 0.0)
    for Nn in [0, 1, 2, 3, 4, 5]:
        cols = []
        for (a, b) in cs:
            for n in range(-Nn, Nn + 1):
                col = []
                for (x1, x2) in arc:
                    zc = complex(x1 - a, x2 - b)
                    col.append(complex(H1(n, abs(zc)) * mp.exp(1j * n * np.angle(zc))))
                cols.append(col)
        A = np.array(cols).T
        rhs = -np.array([np.exp(1j * (x1 * d[0] + x2 * d[1])) for (x1, x2) in arc])
        sol, *_ = np.linalg.lstsq(A, rhs, rcond=None)
        res = np.linalg.norm(A @ sol - rhs) / np.linalg.norm(rhs)
        print(f"T7 two centres, N={Nn}: relative residual of best fit on the arc = {res:.1e}")
    mp.mp.dps = 40


if __name__ == "__main__":
    t1(); t2(); t3(); t4(); t5(); t6(60); t6(90); t7()
