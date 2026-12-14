"""Exact checks for disk-arrays-and-totally-disconnected-singularities.md.

The tests concern circle geometry and the normalization in (9).
They do not infer a scattering theorem from a finite subdivision.
Matrices act on z for parity 0, on its conjugate for parity 1.
Real centers suffice to test both parities and nontrivial cancellations.
"""
from fractions import Fraction

ID = (1, 0, 0, 1, 0)


def mul(x, y):
    a, b, c, d, u = x
    e, f, g, h, v = y
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h, u ^ v)


def inv(x):
    a, b, c, d, u = x
    return (d, -b, -c, a, u)


def same(x, y):
    a, b, c, d, u = mul(x, inv(y))
    return a == d != 0 and b == c == u == 0


def matrix(disk):
    center, radius = disk
    return (center, radius**2-center**2, 1, -center, 1)


def image(prefix, disk):
    """The pole of prefix lies outside disk. Return diameter and center."""
    x, r = disk
    a, b, c, d, _ = prefix
    assert (c*x + d)**2 > c*c*r*r
    lo, hi = sorted(Fraction(a*z+b, c*z+d) for z in (x-r, x+r))
    return hi-lo, (hi+lo)/2


def reduced(word):
    out = []
    for letter in word:
        if out and out[-1] == letter:
            out.pop()
        else:
            out.append(letter)
    return tuple(out)


def verify(disks, sign):
    letters = list(range(len(disks)))
    mirror = {i: disks.index((sign*x, r)) for i, (x, r) in enumerate(disks)}
    gen = [matrix(d) for d in disks]
    L = (sign, 0, 0, 1, 1)

    def product(word):
        y = ID
        for i in word:
            y = mul(y, gen[i])
        return y

    # h is a geometric test map preserving the mark set.
    # There is no assumption that h is a physical zero wall.
    h = mul(product((0, 1)), L)

    def target(g):
        return product(reduced((0, 1) + tuple(mirror[i] for i in g)))

    level = [(i,) for i in letters]
    upper_history = []
    seen = set()
    edges = 0
    scale = 10**18
    for depth in range(1, 10):
        upper = 0
        next_level = []
        for g in level:
            G = product(g)
            a, b, c, d, parity = G
            assert parity == depth % 2
            mark, pole = Fraction(a, c), Fraction(-d, c)
            assert mark not in seen
            seen.add(mark)
            D, center = image(product(g[:-1]), disks[g[-1]])
            assert 2*abs(mark-center) < D
            x, r = disks[g[-1]]
            assert abs(pole-x) < r
            # Exact expression for the absolute coefficient in (8).
            coeff = abs(Fraction(b*c-a*d, c*c))
            assert coeff <= 2*r*D
            upper += -((-scale*D**2)//1)
            B = target(g)
            assert same(mul(inv(B), mul(h, G)), L)
            subtotal = Fraction(0)
            for i in letters:
                if g[-1] == i:
                    continue
                child = g + (i,)
                d_child, center_child = image(G, disks[i])
                assert 2*abs(center-center_child) + d_child < D
                subtotal += d_child**2
                B_child = target(child)
                transition = mul(inv(B_child), mul(B, mul(L, gen[i])))
                assert same(transition, L)
                assert same(mul(B_child, mul(L, inv(product(child)))), h)
                next_level.append(child)
                edges += 1
            assert subtotal < D**2
        assert not upper_history or upper < upper_history[-1]
        upper_history.append(upper)
        level = next_level
    print(disks, len(seen), "marks,", edges, "adjacent pairs,",
          "sum of squared diameters at level 9 <=",
          Fraction(upper_history[-1], scale))


if __name__ == "__main__":
    assert Fraction(1, 4)/(2-Fraction(5, 4))**2 == Fraction(4, 9) < 1
    verify([(-6, 2), (0, 1), (7, 3)], 1)
    verify([(-5, 2), (0, 1), (5, 2)], -1)
