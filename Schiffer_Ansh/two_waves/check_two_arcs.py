"""Exact checks for two-local-arcs-and-two-waves.md. Requires SymPy."""

import sympy as sp


def example():
    z = sp.Symbol("z")
    g = sp.Rational(9, 32) + 155*z/96 + z**2/16
    u = -sp.Rational(1, 3)
    v = g.subs(z, u)
    assert g.subs(z, -1) == -sp.Rational(61, 48)
    assert v == -sp.Rational(1, 4)
    assert g.subs(z, 1/u) == 1/v
    assert sp.diff(g, z).subs(z, -3) > 0 and sp.diff(g, z, 2) > 0
    assert sp.Rational(155, 96) > 1+sp.Rational(9, 32)+sp.Rational(1, 16)
    ratio = v**2/u**2 * sp.diff(g, z).subs(z, 1/u) / sp.diff(g, z).subs(z, u)
    assert ratio == sp.Rational(1071, 2416)
    print("Meeting parameter", v, "derivative ratio", ratio)


def coefficient_identity():
    # In physical coordinates x = X-a. At fixed x the equation reads
    # U_xt = -p Y_t U. The chain rule must give (7) after scaling.
    x, z, t, h, p, dy = sp.symbols("x z t h p dy")
    for j in range(1, 15):
        g = z**j
        physical = (x/t)**j - h**j
        primitive = sp.integrate(physical, (x, 0, t*z))
        transported = t*sp.diff(physical, x).subs(x, t*z)*z - p*t*dy*primitive
        predicted = z*sp.diff(g, z) - p*t**2*dy*(z**(j+1)/(j+1)-z*h**j)
        assert sp.simplify(transported-predicted) == 0
    print("Scaled integral operator checked through order 14.")


if __name__ == "__main__":
    example()
    coefficient_identity()
