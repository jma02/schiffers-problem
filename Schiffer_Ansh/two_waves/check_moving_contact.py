"""Checks for first-contact-at-growing-distances.md.

Requires SymPy and python-flint. The companion check_center_value.py
certifies the radii of the reference pair.
"""

import sympy as sp

from check_center_value import a, b, slope


def check_scaling():
    x, v, z, A, B = sp.symbols("x v z A B", positive=True)
    qa, qb = sp.symbols("qa qb", real=True)
    lam = A/B
    s = sp.sqrt(x*v)
    for m in (1, 20, -1, -20):
        # At a simple zero only the first radial derivative contributes.
        def derivatives(d, q):
            linearization = (x/s)**m*q*(s-d)
            subs = {x: z*(d/B)**2, v: B**2/z}
            return [sp.diff(linearization, y).subs(subs) for y in (x, v)]

        ax, av = derivatives(A, qa)
        bx, bv = derivatives(B, qb)
        am = qa*(lam/B)**m
        bm = qb*B**(-m)
        assert sp.simplify(z**(1-m)*ax - A*am/(2*lam**2)) == 0
        assert sp.simplify(z**(-1-m)*(av-bv) - (A*am-B*bm)/(2*B**2)) == 0
        assert sp.simplify(ax*lam**2-(av-bv)*B**2/z**2-bx) == 0
    print("Four rows of (10) and the derivative equation passed.")


def check_inverse():
    def row(m):
        am = slope(m, a)*(a/b**2)**m
        bm = slope(m, b)/b**m
        assert am/bm > 0 if m == 1 else am/bm < 0
        return a*am/(2*(a/b)**2), (a*am-b*bm)/(2*b**2)

    x, y = row(1)
    u, v = row(20)
    det = x*v-y*u
    assert abs(det) > 0
    print("Scaled positive-row determinant", det)


def check_exponents():
    # Record p for errors O(r**p). Addition of errors takes a maximum.
    eps, initial = -100, -80
    source = max(eps, initial, 20+initial)
    assert max(eps, source+initial) == eps  # derivative at fixed U
    error = 1 + source + initial
    assert error == -139 < initial
    delta = eps-1
    radial = [max(-j+delta, error)-eps for j in (1, 20)]
    assert radial == [-2, -21]
    assert all(2*p+1 < -2 for p in radial)  # after sqrt(r) normalization
    print("Endpoint radial powers", radial)


if __name__ == "__main__":
    check_scaling()
    check_inverse()
    check_exponents()
