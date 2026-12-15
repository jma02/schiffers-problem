"""Exact calculations for geometry-at-denominator-four.md. Requires SymPy."""
from math import gcd
import sympy as s


def checks():
    H, beta, p, lam, K, L, mu, e, A, v2, w23 = s.symbols(
        "H beta p lam K L mu e A v2 w23")
    m = mu/beta
    shift = (1/(mu+1)-1/(m+1))/m
    assert s.cancel(shift + beta*(beta-1)/((mu+1)*(mu+beta))) == 0
    cubic = s.cancel((L+p*lam*shift-K/(mu*(mu+1)))*mu*(mu+1)*(mu+beta))
    assert s.expand(cubic-(L*mu*(mu+1)*(mu+beta)
                           -p*lam*beta*(beta-1)*mu-K*(mu+beta))) == 0
    assert s.expand(s.expand(cubic).coeff(mu, 2) - L*(1+beta)) == 0
    m = H/beta
    coefficient = m*w23/s.expand_func(s.binomial(H+2, 3))
    constant = (coefficient-2*e*A/(H+2)-m*v2)*H*(H+1)*(H+2)/m
    direct = 6*w23-2*e*beta*(H+1)*A-H*(H+1)*(H+2)*v2
    assert s.cancel(constant-direct) == 0
    assert s.expand(direct).coeff(H, 2) == -3*v2
    assert s.cancel((H+2)*coefficient/(beta*m)-6*w23/(beta*H*(H+1))) == 0
    print("Both cubic tests and the correction in (8) verified")
    for R in range(5, 1201):
        if gcd(4, R) != 1:
            continue
        for j in range(3):
            for l in range(4):
                degree = 4*j+l*R
                possible = [n for n in range(degree//R+1) if (degree-n*R) % 4 == 0]
                assert possible == [l]
    print("Boundary exponents verified")


if __name__ == "__main__":
    checks()
