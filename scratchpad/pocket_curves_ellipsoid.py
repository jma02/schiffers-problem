"""Exact (computer-algebra) verification of the separation lemma (S) for
triaxial ellipsoids, used in pocket-curves.md, Section 1.

Ellipsoidal coordinates: alpha_i = a_i^2 (alpha_1 > alpha_2 > alpha_3 > 0),
lambda_1 > -alpha_3 > lambda_2 > -alpha_2 > lambda_3 > -alpha_1 the roots of
    sum_i x_i^2 / (alpha_i + lambda) = 1 ,
    x_i^2 = prod_j (lambda_j + alpha_i) / prod_{l != i} (alpha_l - alpha_i).
f(t) = prod_i (t + alpha_i),  D_j = 4 f(l_j) d_j^2 + 2 f'(l_j) d_j  (= 4 sqrt f d sqrt f d),
Pi_j = prod_{l != j} (l_j - l_l).

Stackel operators (lambda form):
    A_0 = sum_j D_j / Pi_j
    A_1 = sum_j (l_l + l_m) D_j / Pi_j      ({j,l,m} = {1,2,3})
    A_2 = sum_j  l_l l_m   D_j / Pi_j

We check, as identities of rational functions in (alpha, lambda):
  (i)   the coordinate formula for x_i^2 (it solves the defining equation);
  (ii)  A_p = sum_i (c_{p,i} L_i^2 + d_{p,i} P_i^2) as differential operators on
        functions of x (a second order operator without zeroth order term is
        fixed by its values on x_a and x_a x_b), and we solve for the
        constants c, d (they come out polynomial in alpha);
  (iii) [A_1, A_2] = 0, [A_p, Delta] = 0 in Cartesian form, on a generic
        function (exact symbolic).
Run:  python -I pocket_curves_ellipsoid.py
"""
import itertools
import sympy as sp

al = sp.symbols('alpha1:4', positive=True)
lam = sp.symbols('lambda1:4')
X = sp.symbols('X1:4', positive=True)      # X_i = x_i^2
x = sp.symbols('x1:4', positive=True)

t = sp.Symbol('t')
f = sp.prod([t + a for a in al])
fp = sp.diff(f, t)

# (i) coordinate formula
Xl = [sp.prod([lam[j] + al[i] for j in range(3)]) /
      sp.prod([al[l] - al[i] for l in range(3) if l != i]) for i in range(3)]
for j in range(3):
    chk = sp.simplify(sum(Xl[i] / (al[i] + lam[j]) for i in range(3)) - 1)
    assert chk == 0, chk
print("(i) x_i^2 formula solves sum x_i^2/(alpha_i+lambda_j) = 1: OK")

Pi = [sp.prod([lam[j] - lam[l] for l in range(3) if l != j]) for j in range(3)]


def others(j):
    return [l for l in range(3) if l != j]


weights = {
    0: [sp.Integer(1)] * 3,
    1: [sum(lam[l] for l in others(j)) for j in range(3)],
    2: [sp.prod([lam[l] for l in others(j)]) for j in range(3)],
}


def lam_ratio(p, n):
    """(A_p x^n) / x^n as a rational function of lambda, for x^n = prod x_i^{n_i}."""
    tot = 0
    for j in range(3):
        s = sum(sp.Rational(n[i], 2) / (lam[j] + al[i]) for i in range(3))
        sd = -sum(sp.Rational(n[i], 2) / (lam[j] + al[i]) ** 2 for i in range(3))
        fj = f.subs(t, lam[j])
        fpj = fp.subs(t, lam[j])
        tot += weights[p][j] / Pi[j] * (4 * fj * (s ** 2 + sd) + 2 * fpj * s)
    return tot


def Lop(i, g):
    a, b = [(1, 2), (2, 0), (0, 1)][i]
    return x[a] * sp.diff(g, x[b]) - x[b] * sp.diff(g, x[a])


def cart(cs, ds, g):
    out = 0
    for i in range(3):
        out += cs[i] * Lop(i, Lop(i, g)) + ds[i] * sp.diff(g, x[i], 2)
    return out


monos = [n for n in itertools.product(range(3), repeat=3) if 1 <= sum(n) <= 2]
found = {}
for p in range(3):
    cs = sp.symbols('c%d_1:4' % p)
    ds = sp.symbols('d%d_1:4' % p)
    eqs = []
    for n in monos:
        g = sp.prod([x[i] ** n[i] for i in range(3)])
        r_cart = sp.expand(cart(cs, ds, g) / g)
        r_cart = r_cart.subs({x[i]: sp.sqrt(X[i]) for i in range(3)})
        r_cart = r_cart.subs({X[i]: Xl[i] for i in range(3)})
        diff = sp.together(r_cart - lam_ratio(p, n))
        num = sp.expand(sp.numer(diff))
        eqs += sp.Poly(num, *lam).coeffs()
    sol = sp.solve(eqs, list(cs) + list(ds), dict=True)
    assert len(sol) == 1, sol
    sol = {kk: sp.factor(v) for kk, v in sol[0].items()}
    found[p] = ([sol[c] for c in cs], [sol[d] for d in ds])
    print("(ii) A_%d = sum_i c_i L_i^2 + d_i P_i^2 with" % p)
    print("       c =", found[p][0])
    print("       d =", found[p][1])

# (iii) commutators on a generic function, exactly
F = sp.Function('F')(*x)


def Aop(p, g):
    return cart(found[p][0], found[p][1], g)


def lap(g):
    return sum(sp.diff(g, xi, 2) for xi in x)


c12 = sp.simplify(sp.expand(Aop(1, Aop(2, F)) - Aop(2, Aop(1, F))))
print("(iii) [A_1, A_2] F =", c12)
for p in (1, 2):
    cp = sp.simplify(sp.expand(Aop(p, lap(F)) - lap(Aop(p, F))))
    print("(iii) [A_%d, Delta] F =" % p, cp)

# (iv) eigenvalues on separated products: if D_j E_j = R(l_j) E_j with
#      R = r2 l^2 + r1 l + r0, then A_0 = r2, A_1 = -r1 ... check identities
r0, r1, r2 = sp.symbols('r0:3')
R = lambda s: r2 * s ** 2 + r1 * s + r0
for p, expect in [(0, r2), (1, -r1), (2, r0)]:
    v = sp.simplify(sum(weights[p][j] * R(lam[j]) / Pi[j] for j in range(3)) - expect)
    assert v == 0, (p, v)
print("(iv) on products with D_j E = R(l_j) E: A_0 -> r2, A_1 -> -r1, A_2 -> r0: OK")
M = sp.Matrix([[weights[p][j] / Pi[j] for j in range(3)] for p in range(3)])
print("(iv) det of Stackel matrix =", sp.factor(M.det()))
