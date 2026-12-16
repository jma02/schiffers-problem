"""Exact radial polynomial models for least-squares-for-the-largest-obstacle.md.

Use only rational arithmetic. The functions model zero sets and are not
claimed to be total fields. Divide plane integrals by pi and write u=r^2.
"""

from sympy import Matrix, Poly, Rational, Symbol, diff

u = Symbol("u")


def moment(p, a, b):
    coeff = Poly(p, u).all_coeffs()[::-1]
    return sum(c * (b**(i+1)-a**(i+1))/(i+1) for i, c in enumerate(coeff))


def fit(delta, degree):
    h = (u-1)**2*((u-4)**2+delta**2)
    # Rotation and reflection averaging reduces the full vector problem
    # with radial target to P=x p(u)/2. Its divergence after weighting is
    # (u h p)' in dimension two. Total spatial degree is at most 2*degree+1.
    cols = [diff(u**(i+1)*h, u).expand() for i in range(degree+1)]
    if delta == 0:
        assert all(moment(c, 1, 4) == 0 for c in cols)
    gram = Matrix([[moment(c*d, 1, 9) for c in cols] for d in cols])
    rhs = Matrix([moment(c, 1, 9) for c in cols])
    assert rhs == Matrix([9**(i+1)*h.subs(u, 9) for i in range(degree+1)])
    coeff = gram.inv()*rhs
    residual = (1-(Matrix(cols).T*coeff)[0]).expand()
    error = moment(residual**2, 1, 9)
    assert error == 8-(rhs.T*coeff)[0]
    if delta == 0:
        assert error > 3
        assert moment(residual, 1, 4) == 3
        assert (moment((residual-1)**2, 1, 4) +
                moment(residual**2, 4, 9)) == error-3
    return error


if __name__ == "__main__":
    for delta in (0, Rational(1, 2), 2):
        errors = [fit(delta, degree) for degree in (0, 2, 5, 9)]
        assert all(a > b > 0 for a, b in zip(errors, errors[1:]))
        print("delta =", delta, "T_m/pi at 1,5,11,19 =", [round(float(e), 6) for e in errors])
        if delta == 2:
            assert errors[-1] < 3
    print("All normal equations, outer flux and projection error identities passed.")
