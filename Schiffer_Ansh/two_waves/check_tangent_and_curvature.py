"""Coefficient verification for tangent-and-curvature-at-fractional-contacts.md."""
from math import gcd
import sympy as s


def verify():
    x, u, H, m, beta, e, p, ell = s.symbols("x u H m beta e p ell")
    A, B, C, v, w, v2, w2, g, F, q = s.symbols("A B C v w v2 w2 g F q")
    a, c = 1/(H+1), beta/(H+beta)
    X = 1+u+x*(A+B*u+C*u**2)
    dz = X+x*s.diff(X, x)+(beta-1)*u*s.diff(X, u)
    first = v+w*u
    G = 1+x*g+x**2*(q+p*(c-a)*u)

    def primitive(poly):
        # Divide out x^H before and after applying I_0 on the chart.
        return sum(x**(i+1)*u**j*coeff/(H+i+1+(beta-1)*j)
                   for (i, j), coeff in s.Poly(poly*dz, x, u).terms()
                   if i < 2 and j <= 1)

    def coeff(poly, i, j):
        return s.expand(poly).coeff(x, i).coeff(u, j)

    I = primitive(G)
    II = primitive(I)
    assert s.cancel(coeff(I, 2, 1)-(beta*g+(beta+1)*B)/(H+beta+1)) == 0
    assert s.cancel(coeff(II, 2, 1)-(beta*a+c)/(H+beta+1)) == 0
    response = G-e*I+e**2*II/2
    # Contributions from the two different axes at the remote point.
    response += -p*ell*x*u*I + p*x*X*ell*x*u/(m+1)
    response -= (1+m*first*x+(m*(v2+w2*u)+m*(m-1)/2*first**2)*x**2)
    response -= F*x*u*(1+(m+1)*first*x)
    subs = {g:e*a+m*v, F:-e*c-m*w}
    for j in [0, 1]:
        assert s.cancel(coeff(response, 1, j).subs(subs)) == 0
    constant = q-e*(g+2*A)/(H+2)+e**2*a/(2*(H+2))-m*v2-m*(m-1)/2*v**2
    assert s.cancel(coeff(response, 2, 0)-constant) == 0

    J = H*(H+beta+1)
    rhs = (beta-1)*(p*(1+ell)+e**2/2)/(J+beta)
    rhs += e*((beta+1)*(v-B)-e*(beta-1)/2)/J
    residual = (coeff(response, 2, 1).subs(subs)/m).subs(m, H/beta)
    assert s.cancel(residual+ w2-2*v*w-beta*rhs) == 0
    d, b = s.symbols("d b")
    result = s.solve([p*(1+ell)+e**2/2,
                      (beta+1)*(v-B)-e*(beta-1)/2], [ell, B], dict=True)[0]
    assert s.simplify(result[ell].subs(e, p*b)+1+p*b**2/2) == 0
    assert s.simplify(result[B]-(2*e/4-e*beta/(beta+1)+v)) == 0
    print("Both primitives, the constant and mixed equations, and the ratio verified")


def exponents():
    trials = 0
    for Q in range(5, 38):
        for R in range(Q+1, 5*Q):
            if gcd(Q, R) != 1:
                continue
            # r = R/Q. Bound the product sums before the two-power gain.
            assert 4*R < Q*R
            for j in range(3):
                for k in range(5):
                    target = j*Q+k*R
                    representations = [(i, (target-i*R)//Q)
                                       for i in range(target//R+1)
                                       if (target-i*R) % Q == 0]
                    assert representations == [(k, j)]
                    trials += 1
    print("Unique power tests:", trials)


if __name__ == "__main__":
    verify()
    exponents()
