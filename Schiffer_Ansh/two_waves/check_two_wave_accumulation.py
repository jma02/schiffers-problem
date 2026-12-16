"""Checks for two-waves-and-accumulation-on-c2-walls.md. Requires SymPy."""

from fractions import Fraction as Q
from sympy import I, Matrix, cancel, conjugate, diff, expand, symbols


def projected_derivatives():
    z, v = symbols("z v")
    for h in range(3, 15):
        # R_1 is a nonconstant unit and the row ratios are not monomials.
        r = 1 + I*z + z**2
        c2 = 2*z + 3*z**2
        c3 = (3+z)*z**(h-1)
        eta = diff(c3, z)/diff(c2, z)
        L = Matrix([[-c3 + eta*c2, -eta, 1]])
        R = Matrix([r, r*c2, r*c3])
        assert cancel((L*R)[0]) == 0
        assert cancel((L*R.diff(z))[0]) == 0
        poly = v**(h-1) - z**(h-1) - (h-1)*z**(h-2)*(v-z)
        a = Matrix([1, 2*z, 3*z**(h-1)])
        first = Matrix([[3*(h-2)*z**(h-1), -3*(h-1)*z**(h-2)/2, 1]])
        assert expand((first*a.subs(z, v))[0] - 3*poly) == 0
    return 36


def signs_and_moments():
    p, x, y, q, d = symbols("p x y q d", real=True, nonzero=True)
    b = x + I*y
    C = I/b  # Re(b*C)=0
    result = -p**2*b**2*C/2 + p*conjugate(C)
    assert cancel(result + p*(b/conjugate(b))*(1+p*b*conjugate(b)/2)*C) == 0
    # c_2' is real, d_1 is pure imaginary, B' R_1 = -d_1.
    coeff = d/(2*I*q)
    assert expand(coeff + conjugate(coeff)) == 0
    w, slope = symbols("w slope")
    Kz = p*slope + p**2*(w-b)**2/2
    assert expand(Kz.subs(w, b)-Kz.subs(w, 0) + p**2*b**2/2) == 0
    count = 0
    for h in range(3, 61):
        for k in range(41):
            for sign in (1, -1):
                integral = (Q(sign**(h+k), h+k)
                            - Q((h-1)*sign**(h-2)*sign**(k+2), k+2)
                            + Q((h-2)*sign**(h-1)*sign**(k+1), k+1))
                assert integral == Q(sign**(h+k)*(h-1)*(h-2),
                                     (k+1)*(k+2)*(k+h))
                assert integral != 0
                count += 1
    return count


def powers():
    count = 0
    # Use e=O(r^2(1+|log r|)). Every strict power gain beats
    # the fixed logarithmic losses from (22), (26), (27), (28).
    for h in range(3, 61):
        for exponent in range(2, 21):
            target = h + exponent
            for term in (h-3+3*exponent, h+2*exponent,
                         2+h-3+2*exponent, 2+h+exponent,
                         h-1+2*exponent, h+1+exponent):
                assert term > target
                count += 1
    return count


if __name__ == "__main__":
    print(projected_derivatives(), "projection identities")
    print(signs_and_moments(), "nonzero moments and all sign checks")
    print(powers(), "power inequalities")
