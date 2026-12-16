"""Checks for twice-continuously-differentiable-walls.md. Requires SymPy."""

from fractions import Fraction as Q
from math import factorial
from sympy import cancel, diff, symbols


def density_identities():
    # Freeze at a point with c(0)=0 and use e for the trace perturbation F.
    e, b, p, R, Rww, D1, D2, S, U, q = symbols("e b p R Rww D1 D2 S U q")
    delta = -e/R
    ca = Rww*delta/(R+S*delta)
    d1 = D1-p*b*e
    d2 = D2  # H2 has zero linear coefficient at this point.
    assert cancel(diff(ca, e).subs(e, 0) + Rww/R**2) == 0
    coeff = diff(d2-ca*d1, e).subs(e, 0)
    assert cancel(coeff - Rww*D1/R**2) == 0
    assert cancel(coeff.subs(D1, (U-1)*q) - Rww*(U-1)*q/R**2) == 0
    assert coeff.subs(D1, 0) == 0
    assert diff(d1, e) == -p*b
    # Shift the reference second argument only. The mixed derivative vanishes
    # at the base zero, so a model with this jet contributes no linear term.
    u, v, A, C, H = symbols("u v A C H")
    field = A*u + C*v + H*u**2 - p*(A*u**2*v+C*u*v**2)/2
    partial = diff(field, u)
    assert diff(partial.subs({u: 0, v: e}), e).subs(e, 0) == 0
    assert diff(partial.subs({u: e, v: 0}), e).subs(e, 0) == 2*H


def product_examples():
    # h=x^m on [0,1], with epsilon=m*(m-1) bounding the rms of h''
    # and all local mean oscillations.
    for m in range(2, 81):
        eps2 = (m*(m-1))**2
        h2 = Q(1, 2*m+1)
        first = Q(eps2, 4*m-3)
        second = Q(m**4, 4*m-3)
        assert first <= 4*eps2*h2 and second <= 4*eps2*h2

    # h''=log x on [0,1] is unbounded and has bounded mean oscillation.
    # On [a,b] subtract log b. The conditional average of log^2(x/b)
    # is at most its average over [0,b], namely 2. Use epsilon^2=2.
    # Write a polynomial in L=log x as a list of coefficients.
    def mul(a, b):
        out = [Q(0)]*(len(a)+len(b)-1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                out[i+j] += u*v
        return out

    def moment(power, a):
        return sum(c*Q((-1)**j*factorial(j), (power+1)**(j+1))
                   for j, c in enumerate(a))

    h = [Q(-3, 4), Q(1, 2)]  # h=x^2(L/2-3/4)
    hp = [-1, 1]             # h'=x(L-1)
    hpp = [0, 1]
    h2 = moment(4, mul(h, h))
    first = moment(4, mul(mul(h, h), mul(hpp, hpp)))
    second = moment(4, mul(mul(hp, hp), mul(hp, hp)))
    assert first <= 16*2*h2 and second <= 16*2*h2
    return 80


def weights_and_rescaling():
    count = 0
    for n in range(2, 38):
        for j in range(1, n+1):
            # F=t^n, R=1, integrating the symmetric interval inequalities.
            weight = Q(2, 2*n-2*j+1)
            integrated = Q(2, 2*n+1)*(1+Q(2*j, 2*n-2*j+1))
            assert weight == integrated
            count += 1
        for ell in range(1, 13):
            scale = 2**ell
            assert Q(scale**n * scale, scale**(n+2)) == Q(1, scale)
            count += 1
    t, v, r = symbols("t v r")
    for n in range(2, 10):
        poly = sum((r*t)**k/v**(k+1) for k in range(n+1))
        rem = (r*t)**(n+1)/(v**(n+1)*(v-r*t))
        assert cancel(1/(v-r*t) - poly - rem) == 0
        count += 1
    return count


if __name__ == "__main__":
    density_identities()
    print("Density signs and fixed first coordinate verified.")
    print(product_examples(), "product examples and", weights_and_rescaling(),
          "weight or rescaling checks passed.")
