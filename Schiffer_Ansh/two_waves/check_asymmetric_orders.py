"""Checks for sharp-tradeoff-for-the-second-pattern.md (SymPy and mpmath)."""
from functools import lru_cache
import sympy as sp
from mpmath import mp


def identities():
    # Suppress the common Wronskian of J and H. A pair denotes their coefficients.
    def green(x, y):
        return x[0]*y[1] - x[1]*y[0]

    def conjugate(x):
        p, w = map(sp.conjugate, x)
        return p+2*w, -w

    p, w, z, f, g = sp.symbols("p w z f g", complex=True)
    for pair in [(f, g), conjugate((f, g))]:
        assert sp.expand(green(pair, (p, w)) - green(pair, (p, z))
                         - pair[0]*(w-z)) == 0
    flux = lambda v: green(conjugate((p, v)), (p, v))
    term = sp.conjugate(p+w+z)*(w-z)
    assert sp.expand(flux(w)-flux(z)-term-sp.conjugate(term)) == 0
    c, s, d = sp.symbols("c s d", real=True)
    rot = sp.Matrix([[c, -s], [s, c]])
    h = -s*d + sp.I*c*d
    t_factor = sp.simplify((c+sp.I*s)*sp.I/h)
    assert t_factor == 1/d
    assert sp.simplify(sp.diag(rot, rot, t_factor).det() - (c*c+s*s)**2/d) == 0
    print("Green identities and five real equations checked")


def crossing():
    mp.dps = 55
    J, Y = mp.besselj, mp.bessely

    def cross(j, x, y):
        return J(j, x)*Y(j, y)-Y(j, x)*J(j, y)

    a, b = mp.findroot((lambda x, y: cross(1, x, y),
                        lambda x, y: cross(20, x, y)), (19.91, 26.20))
    assert max(abs(cross(j, a, b)) for j in (1, 20)) < mp.mpf("1e-47")
    print("radii", *[mp.nstr(t, 14) for t in (a, b)])
    lam = a/b
    H = lru_cache(None)(mp.hankel1)

    @lru_cache(None)
    def D(n):
        return H(n, b)/H(n, a)

    def A(n):
        return J(n, b)-D(n)*J(n, a)

    def slope(j, r):
        c, s = Y(j, b)/abs(H(j, b)), -J(j, b)/abs(H(j, b))
        return c*J(j, r, 1)+s*Y(j, r, 1)

    qa = {j: slope(j, a) for j in (1, 20)}
    qb = {j: slope(j, b) for j in (1, 20)}
    for j in (1, 20):
        assert abs(D(j)-a*qa[j]/(b*qb[j])) < mp.mpf("1e-46")
    assert qa[1]*qb[1] > 0 > qa[20]*qb[20]
    assert abs(qa[1]**2/qb[1]**2-qa[20]**2/qb[20]**2) > mp.mpf("0.01")
    assert abs(D(41)-mp.conj(D(39))) > mp.mpf("1e-15")
    for n in (39, 41, 60):
        assert abs(A(n)) > mp.mpf("1e-30")
    # Positive-row inputs have unit magnitude. Test both negative-row recoveries.
    print("q, q^2 |x_{1,1-q}|, q^21 |x_{20,20-q}|")
    for q in (50, 80, 160, 320):
        U = mp.matrix([[qb[j], -D(q+j)*lam**(-q)*qa[j]] for j in (1, 20)])
        rhs = mp.matrix([-A(q+1), -mp.j*A(q+20)])
        hb, ha_scaled = mp.lu_solve(U, rhs)
        assert mp.norm(U*mp.matrix([hb, ha_scaled])-rhs) < mp.norm(rhs)*mp.mpf("1e-44")
        vals = []
        for j in (1, 20):
            n = q-j
            shape = qb[j]*mp.conj(hb)-D(n)*lam**(-q)*qa[j]*mp.conj(ha_scaled)
            x = -shape/A(n)
            assert abs(A(n)*x+shape) < abs(shape)*mp.mpf("1e-44")
            vals.append(q**(j+1)*abs(x))
        print(q, *(mp.nstr(val, 10) for val in vals))


if __name__ == "__main__":
    identities()
    crossing()
