"""Algebra in no-contact-along-a-regular-zero-arc.md. Requires SymPy."""
import sympy as sp

z, w, t = sp.symbols("z w t")


def vanishing_mode(n):
    # Harmonic, real on the physical slice, and zero on w=-z.
    return (z**n-(-w)**n)/(2 if n % 2 else 2*sp.I)


def residual(f):
    value = f.subs({z: 1, w: 1})
    return sp.expand(f.subs({z: 1, w: -t}) + value*(t-1)/2)


def check_interval():
    rows = []
    for n in range(1, 21):
        f = vanishing_mode(n)
        assert f.diff(z, w) == 0
        assert sp.expand(f.subs(w, -z)) == 0
        g = residual(f)
        assert g.subs(t, 1) == 0
        if n == 1:
            assert g == 0
        else:
            rows.append([g.coeff(t, j) for j in range(2, 21)])
    assert sp.Matrix(rows).rank() == 19
    # The derivative at t=1 can vanish even for a nonzero residual.
    f = 2*vanishing_mode(3)-vanishing_mode(5)
    g = residual(f)
    assert g.diff(t).subs(t, 1) == 0
    assert g.subs(t, sp.Rational(1, 2)) != 0
    print("Full residual rank on degrees 2 through 20.")
    print("Cubic and quintic example with zero slope:", sp.factor(g))


def check_three_disks():
    # For squared means a + b on the unit disk with orders i and j,
    # the difference in the squared Cauchy-Schwarz bound is a square.
    a, b, x, y = sp.symbols("a b x y", positive=True)
    gap = (a/x**2+b/y**2)*(a*x**2+b*y**2)-(a+b)**2
    assert sp.simplify(gap - a*b*(x/y-y/x)**2) == 0
    print("Three-disk equality identity verified.")


if __name__ == "__main__":
    check_interval()
    check_three_disks()
