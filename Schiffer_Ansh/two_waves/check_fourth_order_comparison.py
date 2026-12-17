"""Exact coefficient checks for the fourth order comparison. Requires SymPy."""
import sympy as sp


def check_second():
    p, a, u, v, w, h, b0, c, r, J = sp.symbols("p a u v w h b0 c r J")
    beta = -p/a
    mu = beta/a
    D = -a**2*u**2/(4*p)
    g = a*u
    x = sp.Symbol("x")

    def moment(polynomial, rate):
        return sp.expand(sum(coef * sp.factorial(i) / rate**(i+1)
                             for (i,), coef in sp.Poly(polynomial, h).terms()))

    # M_1(T), including the first nonlinear term of the Bessel kernel.
    K = p*v*x+(p*(2*w+2*v*h-b0*v)+p**2*v**2*h/2)*x**2
    M = moment(K, a)
    logM = M - M.coeff(x, 1)**2*x**2/2
    assert sp.simplify(logM + beta*v*x +
                       (beta*(2*w-b0*v)+2*mu*v)*x**2) == 0
    # First inverse at C, where the large argument is S^2.
    K = 2*p*c*x+(6*p*c*h+2*p**2*c**2*h)*x**2
    M = moment(K, g)
    logM = M - M.coeff(x, 1)**2*x**2/2
    s = -(J+r**2)/2
    init = (g*r-2*p*c/g)*x + (2*p*c/g**2-g**2*(s+r**2/2))*x**2
    V = (g*r-4*p*c/g)*x+(c/D-2*p*D*J)*x**2
    assert sp.simplify(init-logM-V) == 0
    assert sp.simplify((g*r-4*p*c/g-2*beta*v/u)/a
                       - u*(r+(c-v/2)/D)) == 0
    assert sp.simplify(2*mu*v/u**2-v/(2*D)) == 0


def check_moments():
    x, h, v, c, lam, g, delta = sp.symbols("x h v c lam g delta")
    leading = []
    for m, L, t0 in [(1, lam, v), (2, sp.Integer(1), c)]:
        # Differentiate the shifted coordinate in the scaled variable.
        shift = x/(1-h*x)
        kernel = delta**2*x**(-m)/L*sp.diff(t0*L*shift**m, h)
        P = sp.series(kernel, x, 0, 5).removeO().expand()
        for n in range(1, 5):
            assert sp.degree(P.coeff(x, n), h) == n-1
        leading.append(-6*P.coeff(x, 4).coeff(h, 3)/(delta*g)**4)

        # Count both degrees for every possibly contributing t and all
        # input monomials through degree four, including the finite case.
        for t in range(4):
            for initial in range(5):
                for large in (True, False):
                    power = m*(t+1) if large else 0
                    # Sparse exponent sets for the products avoid
                    # cancelling terms when coefficients happen to agree.
                    def times(A, B):
                        return {(i+j, b+d) for i, b in A for j, d in B
                                if i+j <= initial+4+power}
                    deriv = {(i+1+s, s) for i in range(m, 6)
                             for s in range(5)}
                    diffs = {(i+s, s) for i in range(m, 6)
                             for s in range(1, 5)}
                    terms = times(deriv, {(initial+s, s) for s in range(5)})
                    for _ in range(t):
                        terms = times(terms, diffs)
                    for degree, moment in terms:
                        n = degree-power-initial
                        assert n-moment >= (1 if large else 2)
                        if degree-power == 4 and 2*(t+1)-moment-1 == -2:
                            assert large and t == initial == 0
    assert sp.simplify(leading[0]-leading[1] -
                       24*(5*c-v)/(g**4*delta**2)) == 0
    assert sp.solve([v-2*c, v-5*c], (c, v)) == {c: 0, v: 0}


if __name__ == "__main__":
    check_second()
    check_moments()
    print("Passed: two second-order multipliers, sign equations, moment bounds, fourth-order ratios.")
