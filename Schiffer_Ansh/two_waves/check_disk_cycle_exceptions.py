"""Exact finite checks for arbitrary-disk-count-algebraic-exceptions.md."""
from fractions import Fraction as F
from itertools import product


DISKS = [(F(0), F(1)), (F(5), F(4)), (F(-8), F(1))]
T, Q = F(17), F(23)


def words(depth):
    for length in range(1, depth+1):
        for w in product(range(len(DISKS)), repeat=length):
            if all(a != b for a, b in zip(w, w[1:])):
                yield w


def original(w):
    # All original centers are real, so the two maps agree numerically.
    x, dx = T, F(1)
    for i in w:
        c, s = DISKS[i]
        dx *= -s/(x-c)**2
        x = c+s/(x-c)
    return x, dx


def transformed(w):
    # Treat the two input poles independently as in the polynomial test.
    for n, i in enumerate(w):
        c, s = DISKS[i]
        den = (c-T)*(c-Q)-s
        zout, wout = (c-Q)/den, (c-T)/den
        other, target = (zout, wout) if n % 2 == 0 else (wout, zout)
        scale = s/den**2
        if n == 0:
            u, v = target, scale
        else:
            u, v = target+scale/(u-other), -scale*v/(u-other)**2
    return u, v


def cycle(p, q):
    m = 0
    while m < min(len(p), len(q)) and p[m] == q[m]:
        m += 1
    return ([p[:i] for i in range(m, len(p)+1)]
            + [q[:i] for i in range(len(q), m, -1)])


def main():
    lists = list(words(6))
    old = {w: original(w) for w in lists}
    new = {w: transformed(w) for w in lists}
    for w in lists:
        x, dx = old[w]
        pole = Q if len(w) % 2 else T
        assert new[w] == (1/(x-pole), -dx/(x-pole)**2)
    count = 0
    for p, q in product(lists, repeat=2):
        if p[0] != q[0] or len(p) % 2 == 0 or len(q) % 2:
            continue
        path = cycle(p, q)
        assert len(set(path)) == len(path)
        if len(path) == 2:
            continue
        assert len(path) >= 4 and len(path) % 2 == 0
        # Test the leading coefficient in Q at each odd vertex.
        for i, word in enumerate(path):
            if len(word) % 2 == 0:
                continue
            left, right = path[i-1], path[(i+1) % len(path)]
            assert len(left) % 2 == len(right) % 2 == 0
            assert old[word][1] != 0
            assert -old[word][1]*(new[right][0]-new[left][0]) != 0
            count += 1
        # Sum around the simple cycle and along the two full paths.
        def edge(x, y):
            a, b = new[x]
            c, d = new[y]
            return b*c-d*a

        def path_sum(w):
            return sum(edge(w[:i], w[:i+1]) for i in range(1, len(w)))

        area = sum(edge(path[i-1], w) for i, w in enumerate(path))
        assert area == path_sum(p) + edge(p, q) - path_sum(q)
    print(len(lists), "transformed lists and", count, "double-pole tests passed")


if __name__ == "__main__":
    main()
