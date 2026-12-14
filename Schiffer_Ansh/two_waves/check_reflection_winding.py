"""Exact winding numbers for f(t) = a(t+t^2/10), and sample counts.
Requires SymPy. All paths below are circles in the parameter plane.
"""
import sympy as sp

centers = (sp.Rational(3, 4), sp.I*sp.Rational(3, 4))


def indices(center, radius, s):
    def inside(root):
        d = sp.simplify(sp.Abs(root-center)**2-radius**2)
        assert d != 0
        return int(bool(d < 0))

    # f(t)-f(s) and f(1/t)-f(conj(s)), respectively.
    first = inside(s)+inside(-10-s)
    second = inside(1/sp.conjugate(s))+inside(-1/(10+sp.conjugate(s)))-2*inside(0)
    return first, second


if __name__ == "__main__":
    real_wall = [indices(0, sp.Integer(1), s) for s in centers]
    assert real_wall == [(1, -1)]*2
    rows = [[indices(center, sp.Rational(1, 10), s) for s in centers] for center in centers]
    matrix = sp.Matrix([[a+b for a, b in row] for row in rows])
    assert matrix == sp.eye(2)
    assert matrix.T*sp.ones(2, 1) == sp.ones(2, 1)
    print("Physical wall", real_wall, "and two interior loops", rows)
    for p in (2, 4):
        # Two component coordinates, with local nullities zero and one.
        block1 = sp.eye(p)
        block2 = sp.eye(p)[:, :p-1]
        joint = sp.diag(block1, block2)
        assert joint.rank() == 2*p-1
        print("Real field count", p, "sample minimum dimension", joint.rank())
