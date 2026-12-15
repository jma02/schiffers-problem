"""Finite checks for paired-continuation-with-two-unbounded-edges.md.

Run with Python 3 and SymPy. The boundary and infinite-series arguments
are in the note. No far-field identity is inferred from floating point data.
"""
from math import exp, log
import sympy as sp


def primitives():
    s, u, x, b, p, v, y, delta = sp.symbols("s u x b p v y delta")
    coeffs = sp.symbols("d0:5")
    d = sum(c*s**j for j, c in enumerate(coeffs))

    def integrate_from_base(f, end):
        return sp.integrate(f.subs(s, u), (u, b, end))

    # Nonlinear horizontal projection tests where the Jacobian enters.
    xi = s + s**2
    dx = sp.diff(xi, s)

    def J(f):
        return dx * integrate_from_base(f, s)

    field = integrate_from_base(d, s)
    M = integrate_from_base(field*dx, x)
    N = integrate_from_base((xi.subs(s, x)-xi)*field*dx, x)
    # exp(-p(y+delta)J) exp(pyJ) applied to d, through order 2 in J.
    terms = [d, J(d), J(J(d))]
    psi = sum(
        (-p*(y+delta))**i*(p*y)**j * integrate_from_base(terms[i+j], x)
        / (sp.factorial(i)*sp.factorial(j))
        for i in range(3) for j in range(3-i)
    ).expand()
    for a, z in enumerate([field.subs(s, x), -p*M, p**2*N/2]):
        assert sp.expand(psi.coeff(delta, a)-z) == 0
    # b'=1, Y'=v. At a terminal zero the moving upper endpoint
    # contributes zero to M'. Compute the rest from the coefficient rates.
    rate = sp.Poly(-p*v*J(d), s)
    # Include higher powers in D_w even though the test D has degree 4.
    def differentiate(f):
        return sp.diff(f, b) + sum(
            rate.nth(j) * integrate_from_base(
                integrate_from_base(s**j, s)*dx, x
            ) for j in range(rate.degree()+1)
        )
    assert sp.expand(differentiate(M)+(xi.subs(s, x)-xi.subs(s, b))*d.subs(s, b)
                     +p*v*N) == 0
    print("Nonlinear projection: both moments and their signs verified.")


def damping(power, scale):
    # exp(-scale * 2**power), avoiding overflow outside double range.
    if power > 16:
        return 0.0
    if power < -60:
        return 1.0
    return exp(-scale * 2.0**power)


def finite_sums():
    samples = 0
    for J in range(3, 101):
        earlier = sum(4.0**(j-J)*J/j for j in range(2, J))
        later = sum(4.0**(j-J)*J/j*damping(2**j-2**J, 0.1)
                    for j in range(J+1, J+11))
        assert earlier+later < 0.52
        # Eight depths h between 1/n_(J+1) and 1/n_J.
        for m in range(8):
            exponent = 2**J + m * 2**(J-3)
            normalized = sum(4.0**(j-J)*J/j*damping(2**j-exponent, 1.0)
                             for j in range(2, J+11))
            assert normalized < 6.0
            assert normalized*4.0**J/J/(exponent*log(2))**2 < 13.0/J
            samples += 1
    print(samples, "depths checked. Last earlier-term bound:", earlier)


if __name__ == "__main__":
    primitives()
    finite_sums()
