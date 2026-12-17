"""Exact checks for several partial circular walls."""
from fractions import Fraction as Q
from itertools import product
import sympy as sy


def geometry():
    centers = [-3, 3]
    for c in centers:
        a = sy.sign(c)*sy.sqrt(8)
        assert sy.simplify(c+1/(-a-c)-a) == 0
    seen = set()
    for c in centers:
        p = Q(c)
        for j in range(9):
            assert p not in seen
            seen.add(p)
            assert abs(p-c) < 1
            assert abs(float(p)-float(sy.sign(c)*sy.sqrt(8))) < 0.18 * (1/25)**j
            c = -c
            p = c+1/(p-c)

    # A third, differently sized, disk. Use real centers so the two
    # holomorphic reflection steps have identical rational entries.
    centers = (-3, 3, 10)
    radii = (1, 1, 2)
    rho = max(Q(radii[i]**2, (abs(centers[i]-centers[j])-radii[j])**2)
              for i in range(3) for j in range(3) if i != j)
    assert rho < 1
    def matrix(word):
        a, b, c, d = 1, 0, 0, 1
        for i in word:
            t, r = centers[i], radii[i]
            h = r*r-t*t
            a, b, c, d = t*a+h*c, t*b+h*d, a-t*c, b-t*d
        return a, b, c, d

    seen = set()
    for n in range(1, 8):
        for word in product(range(3), repeat=n):
            if any(i == j for i, j in zip(word, word[1:])):
                continue
            a, b, c, d = matrix(word)
            image = Q(a, c)
            assert image not in seen
            seen.add(image)
            e, _, g, _ = matrix(word[::-1])
            assert Q(-d, c) == Q(e, g)
            leading = Q(b*c-a*d, c*c)
            assert 0 < abs(leading) <= radii[word[0]]**2 * rho**(n-1)
            assert abs(image-centers[word[-1]]) < radii[word[-1]]
            # From the reverse word's pole, append each of the three
            # steps and evaluate in the infinite coordinate X.
            neighbors = set()
            for i in range(3):
                u, v, w, z = matrix(word+(i,))
                limit = Q(v*c-u*d, z*c-w*d)
                assert limit == centers[i]
                assert Q(u*b-v*a-limit*(w*b-z*a), z*c-w*d) == radii[i]**2
                neighbors.add(limit)
            assert len(neighbors) == 3
    print(len(seen), "distinct reduced lists checked")


def last_integral():
    p, y, a, alpha, T, b, s = sy.symbols("p y a alpha T b s", nonzero=True)
    g = alpha*a
    def correction(sign):
        return 2*p*y*(T-b)/(sign*g*s**3)+6*p*y*(T-b)/(g**2*s**4)
    summed = (correction(1)+correction(-1)).subs(T, a*s)
    assert sy.limit(summed*s**3, s, sy.oo) == 12*p*y*a/g**2
    beta = -p/alpha
    for sign in (1, -1):
        term = correction(sign).subs(T, a*s)/(sign*alpha)-beta*y/(alpha*s**2)
        assert sy.limit(s**2*term, s, sy.oo) == 3*p*y/alpha**2


if __name__ == "__main__":
    geometry()
    last_integral()
    print("Limit points, pole positions, contraction, neighbor and sign checks passed.")
