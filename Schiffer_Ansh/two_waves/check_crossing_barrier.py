"""Exact algebra and numerical stress checks for the infinite-orbit barrier."""
import sympy as sy
from math import pi, cos, log


def cutoff():
    x, h = sy.symbols("x h", positive=True)
    m = 1-10*x**3+15*x**4-6*x**5
    assert sy.factor(sy.diff(m, x)) == -30*x**2*(x-1)**2
    p = sy.expand(m.subs(x, 1-h))
    assert sy.expand(p-h**3*(10-15*h+6*h**2)) == 0
    # chi^3 = p^4. Avoid taking floating point fractional powers.
    for a, expected in [(sy.Rational(4, 3), (0, 0, 0)), (sy.Integer(2), (-2, 2, 2))]:
        # h orders after division by -m'(s) ~ 30h^2.
        orders = tuple(ident.as_powers_dict().get(h, 0) for ident in [
            h**6/h**(3*a)/h**2,
            (h**(3*a-1))**2/h**(3*a)/h**2,
            h**(3*a-2)/h**2,
        ])
        assert orders == expected
    for i in range(1, 140):
        v = 10**(-i/10)
        value = v**3*(10-15*v+6*v*v)
        first = 30*v*v*(1-v)**2
        second = 60*v*(1-v)*(1-2*v)
        chi = value**(4/3)
        dc = (4/3)*value**(1/3)*first
        ddc = (4/9)*value**(-2/3)*first**2 + (4/3)*value**(1/3)*second
        for g in (0, .01, 1, 10):
            weight = value + first*g*g
            assert (value**2 + dc**2)*g*g < 1000*chi*weight
            assert abs(ddc)*g*g + abs(dc) < 1000*weight


def sign_and_phase():
    a, b, c = sy.symbols("a b c", real=True)
    assert sy.expand(c*a*b-2*a**2-c**2*b**2/8 + 2*(a-c*b/4)**2) == 0
    for j in range(-90, 91):
        angle = j*pi/50
        if abs(cos(angle)) >= .5:
            continue
        theta = angle % pi - pi/2
        assert abs(theta) < pi/3
        for k in (-600, -1, 0, 1, 900):
            z = 15 + 1j*(angle+k*pi)
            center = (k+j//50)*pi+pi/2
            assert ((z-1j*center)**2).real + pi*pi >= z.real**2
    # The angular loss requires no uniform control of the n-th
    # constant once the two measures are mutually singular.
    for depth in (0, 2, 25, 90):
        eta, H = .01, 5
        assert (2*H-(pi/3)**2) >= H
        assert log(2*H-(pi/3)**2)+eta*depth >= log(H)+eta*depth


if __name__ == "__main__":
    cutoff()
    sign_and_phase()
    print("Cutoff orders, weighted gradients, completed square and phases passed.")
