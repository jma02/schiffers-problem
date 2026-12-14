"""Check the zero-extension sign in (4) and the matrix in (7)."""
import mpmath as mp
import sympy as sp


def zero_extension():
    # Radial Dirichlet solution outside a movable circle, zero inside.
    # Its unscaled outward derivative at the wall is -2/(pi R).
    mp.mp.dps = 40
    k = mp.mpf("1.7")
    r0, end = mp.mpf("1.1"), mp.mpf("2.3")
    for h in [mp.mpf(".05"), mp.mpf("-.05"), mp.mpf(".002")]:
        def integral(radius):
            J = mp.besselj(0, k*radius)
            Y = mp.bessely(0, k*radius)

            def integrand(r):
                u = mp.besselj(0, k*r)*Y - mp.bessely(0, k*r)*J
                # psi = (r-r0)*(end-r)^4, with vanishing outer Cauchy data.
                a, b = r - r0, end - r
                dpsi = b**4 - 4*a*b**3
                ddpsi = -8*b**3 + 12*a*b**2
                return 2*mp.pi*r*u*(ddpsi + dpsi/r + k**2*a*b**4)

            return mp.quad(integrand, [radius, end])

        lhs = (integral(r0+h) - integral(r0))/abs(h)
        rhs = -4*mp.sign(h)*(end-r0-h)**4
        assert abs(lhs-rhs) < mp.mpf("1e-32")
        print("Shift", mp.nstr(h, 4), "absolute error", mp.nstr(abs(lhs-rhs), 3))


def two_columns():
    # Equation (7), with q = H_y(eta), r = H_y(B).
    a, b, z, dz, dB, p = sp.symbols("a b z dz dB p", nonzero=True)
    q, r = sp.Matrix([z/a, a/z]), sp.Matrix([z/b, b/z])
    moment = (r*dB-q)/(p*dz)
    matrix = r.row_join(-p*moment)
    assert sp.simplify(matrix.det() - (a**2-b**2)/(a*b*dz)) == 0
    assert sp.simplify(matrix*sp.Matrix([dB, dz])-q) == sp.zeros(2, 1)
    print("Independent columns and determinant in (7) passed.")


if __name__ == "__main__":
    two_columns()
    zero_extension()
