"""Finite rational checks for partial-circular-walls.md, Section 1."""
from fractions import Fraction as F
from itertools import product

# Radius one, real centers. A word acts on z or conjugate z according
# to parity. Its real matrix acts on infinity and on real arguments.
centers = (-5, 0, 5)
radius = F(1, 4)
identity = (1, 0, 0, 1)


def inversion(x):
    return x, 1-x*x, 1, -x


def mul(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def matrix(word):
    result = identity
    for x in word:
        result = mul(result, inversion(x))
    return result


def reduce_word(word):
    out = []
    for x in word:
        if out and out[-1] == x:
            out.pop()
        else:
            out.append(x)
    return out


def check():
    for i in centers:
        assert matrix((i, i)) == identity
        for j in centers:
            if i != j:
                # Entire closed disk of radius 1/4 about j goes into
                # the disk of radius 1/4 about i by the triangle inequality.
                assert 1/(abs(i-j)-radius) < radius
    count = 0
    for n in range(1, 10):
        for word in product(centers, repeat=n):
            reduced = reduce_word(word)
            M = matrix(word)
            assert M == matrix(reduced)
            count += 1
            if not reduced:
                continue
            a, b, c, d = M
            assert c != 0
            limit, pole = F(a, c), F(-d, c)
            assert abs(limit-reduced[0]) < radius
            assert abs(pole-reduced[-1]) < radius
            assert matrix(tuple(reversed(word)))[2] != 0
            e, _, g, _ = matrix(tuple(reversed(word)))
            assert F(e, g) == pole
            residue = F(b*c-a*d, c*c)
            assert 0 < abs(residue) <= (10+2*radius)**2
            t = 11
            assert F(a*t+b, c*t+d) == limit+residue/(t-pole)
    print(count, "words passed the pole, residue and cancellation checks.")


if __name__ == "__main__":
    check()
