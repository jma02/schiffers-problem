"""Checks for opposites-at-zero.md. Requires SymPy."""
import cmath
import math
import sympy as sp

a, g, c, b, x, d, e, f = sp.symbols('a g c b x d e f')
D = a-g
# x, d, e, f stand for the correction and three successive derivatives.
def dy(r):
    return sp.diff(r, x)*d+sp.diff(r,d)*e+sp.diff(r,e)*f


def equation(r):
    return (sp.diff(dy(r), b)+g*dy(r)
            +(c*D+(a-2*g)*d)*sp.diff(r, b)
            -(c+d)*sp.diff(r,b,2)+g*D*d*r)


def correction():
    r = 1-g*b*d/c+(g**2*b**2/(2*c**2*D)+a*g*b/(c**2*D**2))*e
    residual = sp.Poly(sp.cancel(equation(r)), d,e,f)
    for powers, coeff in residual.terms():
        # d is O(1/Y^2), e is O(1/Y^3), and f is smaller still.
        assert powers[2] or powers[0]+powers[1] >= 2 or coeff == 0
    delta = (r-1)/D
    opposite = delta.subs({a:-a,g:-g}, simultaneous=True)
    assert sp.simplify(delta-opposite-2*a*g*b*e/(c**2*D**3)) == 0
    print("Mixed equation and opposite-shift coefficient passed.")


def moments():
    # In the normalized Gaussian integral with kernel exp(-T*theta^2),
    # odd leading order 2l+1 couples linearly to a shift A/T.
    z, t, A, B, p = sp.symbols("z t A B p")
    for l in range(6):
        n = 2*l+1
        term = (sp.I*z+t*A)**n + t*B*(sp.I*z+t*A)**(n+1)
        coeff = sp.expand(term).coeff(t, 1)
        value = sum(coeff.coeff(z, 2*j)*sp.factorial2(2*j-1)/2**j
                    for j in range(l+2))
        slope = sp.diff(value, A)
        assert slope == n*(-1)**l*sp.factorial2(2*l-1)/2**l
        assert sp.diff(value, A, 2) == 0
    print("Odd Gaussian root is simple through order 11.")


def slit():
    for w in [1.02, 1.5, 2., 7.]:
        peak = w+1/w
        assert peak > 2.
        for j in range(501):
            r = 1+(w-1)*j/500
            assert 2-1e-14 <= r+1/r <= peak+1.e-14
            assert 1-1/r**2 >= 0
    for radius in (1.02, 1.5, 4):
        for arg in (.17, 1.1, 1.57, 2.99):
            w = radius*cmath.exp(1j*arg)
            P = w+1/w
            angle = math.pi/2-abs(P.imag)/(10*(2+abs(P)))
            for sign in [-1, 1]:
                v = cmath.exp(-1j*sign*angle)
                assert (sign*P*v).real > 2*abs(v.real)
    print("Radial phase and two visibility windows passed.")


if __name__ == "__main__":
    correction()
    moments()
    slit()
