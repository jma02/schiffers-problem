"""Supplementary exact checks for when-components-approach-a-zero-wall.md.

Requires SymPy. The proofs of compactness and of the limiting PDEs are analytic.
"""
import sympy as sp


def check_scaling():
    # Independent Helmholtz fields on a straight wall, after removing
    # the common linear part. Keep the wave number arbitrary.
    x, y, k, h = sp.symbols("x y k h", positive=True)
    t = k/sp.sqrt(2)
    u = sp.sin(k*x)/k
    v = sp.sin(t*x)*sp.sin(t*y)/t**2
    for f in (u, v):
        assert sp.simplify(f.diff(x, 2)+f.diff(y, 2)+k**2*f) == 0
        assert f.subs(x, 0) == 0
    jets = sp.Matrix([[f.diff(x), f.diff(x, y)] for f in (u, v)])
    assert jets.subs({x: 0, y: 0}) == sp.eye(2)
    for f, degree, limit in [(u, 1, x), (v, 2, x*y)]:
        scaled = f.subs({x: h*x, y: h*y})/h**degree
        assert sp.simplify(sp.limit(scaled, h, 0)-limit) == 0
    print("PDE, wall jets, and both scaling limits verified.")


def check_slopes():
    z, w, change, slope = sp.symbols("z w change slope")
    u = (z+w)/2
    v = (z**2-w**2)/(4*sp.I)
    eq = []
    for field, defect in [(u, change), (v, 0)]:
        assert sp.expand(field.subs(w, -z)) == 0
        eq.append((field.diff(z)+defect+slope*field.diff(w)).subs({z: 1, w: -1}))
    assert sp.solve(eq, (slope, change), dict=True) == [{slope: -1, change: 0}]
    print("Both zero slopes force zero first-row derivative change.")


def check_barrier():
    # On the exterior of a circle of radius 2: d=r-2, Delta d=1/r.
    # k=1, 0 <= d <= 2*l <= 1/100. Test the rim dichotomy used
    # in Section 3 for error constant 1 and both choices of j.
    d, l, y = sp.symbols("d l y", nonnegative=True)
    A, B, L = 160, 32, 8
    lmax = sp.Rational(1, 200)
    for j in (0, 1):
        F = (j+A*l)*d-B*d**2+L*y**2
        lap = F.diff(d, 2)+F.diff(d)/(2+d)+F.diff(y, 2)
        assert sp.expand((lap+2*B-2*L)*(2+d)).simplify() == F.diff(d)
        upper = -2*B+2*L+(j+A*lmax)/2+(j+A*lmax)*2*lmax+4*L*lmax**2
        assert upper < 0
        assert A-2*B > 2 and L > 4  # either d >= l/2 or |y| >= l/2
    print("Distance barrier inequalities verified for both signs on the model disk.")


if __name__ == "__main__":
    check_scaling()
    check_slopes()
    check_barrier()
