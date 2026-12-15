"""Exact certificate for fractional-denominator-at-most-four.md.

Requires SymPy and python-flint. No floating point estimates.
"""
import sympy as s
from flint import fmpz_mpoly_ctx


def symbolic():
    H, t, e, p, A, d3, C, w = s.symbols("H beta e p A d3 C w")
    ell = -1-e**2/(2*p)
    B = -e*(t-1)/(2*(t+1))
    d = e/4
    J, Y = H*(H+t+2), H*(H+2*t+1)
    a, c = 1/(H+1), t/(H+t)
    g, F = e*a, -e*c-(H/t)*w
    L1 = p*(c-a)

    # Equation (8), first row.
    B2 = (2*d*(A+B)+3*d3+p*(t/(t+1)-s.Rational(1, 2))
          -e*(t*(A+e/4)+(t+1)*B)/(t+2)
          +e**2*t/(2*(t+2))*(s.Rational(1, 2)+1/(t+1)))
    C2 = (2*d*(B+C)+3*d3-e*2*t*C/(2*t+1)
          +e**2*t**2/(2*(t+1)*(2*t+1))
          +p*ell*(1/(t+1)-s.Rational(1, 2)))
    T1 = -e**2*(t-2)*A/2-e*(t+2)*B2-p*e*t*(t-1)/(2*(t+1))
    T2 = -e**2*(2*t-1)*C/2-e*(2*t+1)*C2-e*(p/2+e**2/4)*(t-1)/(t+1)

    def zero(expr):
        assert s.cancel(s.together(expr)) == 0

    zero((t+2)*T2-(2*t+1)*T1-e*(t-1)*(2*p*(t-1)-e**2)/2)

    # Check both x^3 equations, omitting the common free B_i coefficient.
    a1 = (g+2*A)/(H+2)
    c1 = (t*g+(t+1)*B)/(H+t+1)
    a20, c20 = a/(H+2), (c+t*a)/(H+t+1)
    q = e*a1-e**2*a20/2
    c2 = (L1+t*q+(t+1)*B*g+(t+2)*B2)/(H+t+2)
    c21 = (c1+t*a1+2*A*c+(t+1)*B*a)/(H+t+2)
    c30 = (c20+t*a20)/(H+t+2)
    rhs1 = (p*(c1+A*c-a1-B*a)-e*c2+e**2*c21/2-e**3*c30/6
            +p*ell*(c*A-2*A/(H+2)))
    R1 = (t+1)/(J+t+1)+2*(t-2)/(J+2*t)
    zero(rhs1*(H+t+2)-T1-t*e*(p/2+e**2/12)*R1)

    c12 = 2*t*C/(H+2*t)
    c22 = ((2*t+1)*C2+2*t*C*g+t*L1)/(H+2*t+1)
    c212 = (c12+t*c1+(t+1)*B*c+2*t*C*a)/(H+2*t+1)
    c302 = (t*c20+t*c/(H+2*t))/(H+2*t+1)
    remote = p*ell*(c*B+w+F*t/(H+2*t)-w*a-((t+1)*B-e*c)/(H+t+1))
    rhs2 = p*(c12-C*a)-e*c22+e**2*c212/2-e**3*c302/6+remote
    R2 = (2*t-1)/(Y+2*t)-(t+1)/2/(Y+t*(t+1))
    W = (2*t-1)*(p+e**2/2)*(C-w)
    zero(rhs2*(H+2*t+1)-T2-W*Y/(Y+2*t)-t*e*(p+e**2/3)*R2)

    U1, U2 = (H+t+2)/((H+1)*(H+2)), (H+2*t+1)/(H+1)
    choose4 = s.expand_func(s.binomial(H+3, 4))
    zero((H/t)*(H+3)*(H+t+2)/choose4-24*U1/t)
    zero((H/t)*(H+3)*(H+2)/2*(H+2*t+1)/choose4-12*U2/t)
    zero((J+t+1)*(J+2*t)*R1-(t-1)*(3*J+4*(t+1)))
    zero(2*(Y+2*t)*(Y+t*(t+1))*R2-2*(2*t-1)*(Y+t*(t+1))+(t+1)*(Y+2*t))
    zero((J+t+1)*(J+2*t)*U1-(H+t)*(H+t+1)*(H+t+2))
    zero((Y+2*t)*(Y+t*(t+1))*U2-(H+2*t+1)*(H+2*t)*(Y+t*(t+1)))
    print("Two rational identities, constant relation and denominator clearing verified")


def det(v, w, z):
    return (v[0]*(w[1]*z[2]-w[2]*z[1]) - v[1]*(w[0]*z[2]-w[2]*z[0])
            + v[2]*(w[0]*z[1]-w[1]*z[0]))


def certificate():
    ctx = fmpz_mpoly_ctx.get(("t", "x1", "x2", "x3"), "lex")
    t, x, y, z = ctx.gens()
    beta = 2+t
    a = 5*beta+x
    b = a+5*beta+y
    c = b+5*beta+z

    def rows(H):
        J = H*(H+beta+2)
        Y = H*(H+2*beta+1)
        D1 = (J+beta+1)*(J+2*beta)
        D2 = (Y+2*beta)*(Y+beta*(beta+1))
        M1 = (H+beta)*(H+beta+1)*(H+beta+2)
        M2 = (H+2*beta+1)*(H+2*beta)*(Y+beta*(beta+1))
        N1 = (beta-1)*(3*J+4*(beta+1))
        N2 = 2*(2*beta-1)*(Y+beta*(beta+1))-(beta+1)*(Y+2*beta)
        return D1, -J*D1, -M1, -N1, D2, -Y*D2, Y*(Y+beta*(beta+1)), M2, -N2

    D, J, U, R, E, Y, Z, V, S = zip(*(rows(h) for h in (a, b, c)))
    d1, d2 = det(D, J, U), det(E, Y, Z)
    n1, n2 = det(R, J, U), det(S, Y, Z)
    nL, nV = det(D, J, R), det(V, Y, Z)

    def numerator(P, T, required):
        return ((beta+2)*(T*n2*d1+P*nL*nV)
                -2*(2*beta+1)*P*n1*d2-2*required*d1*d2)

    def check(name, poly, expected):
        coeffs = poly.coeffs()
        stats = poly.total_degree(), len(coeffs), min(coeffs)
        assert stats == expected
        assert all(value > 0 for value in coeffs)
        assert poly(0, 0, 0, 0) > 0
        print(name, "degree, count, minimum:", stats)

    check("Delta1", d1, (13, 2064, 1))
    check("Delta2", d2, (13, 1988, 2))
    check("constant", numerator(6*beta, 12*beta, 12*(beta-1)**2), (29, 31142, 36))
    check("linear", numerator(beta, 4*beta, -6*(beta-1)), (29, 31142, 6))


if __name__ == "__main__":
    symbolic()
    certificate()
