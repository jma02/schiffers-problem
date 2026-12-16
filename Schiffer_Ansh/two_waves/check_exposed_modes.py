"""Algebra in exposed-walls-near-the-crossing.md. Python 3."""

from itertools import permutations


def determinant(rows):
    n = len(rows)
    total = 0
    for sigma in permutations(range(n)):
        value = 1
        for i, j in enumerate(sigma):
            value *= rows[i][j]
            for h in range(i):
                if sigma[h] > j:
                    value = -value
        total += value
    return total


def angular():
    # Columns cos(19t), sin(19t), cos(21t), sin(21t).
    # Twice cos(t)cos(20t), cos(t)sin(20t), sin(t)cos(20t), sin(t)sin(20t).
    rows = [[1, 0, 1, 0], [0, 1, 0, 1], [0, -1, 0, 1], [1, 0, -1, 0]]
    assert abs(determinant(rows)) == 4
    # Independently multiply Laurent coefficient pairs scaled by 2.
    def terms(m, sine):
        return {m: -1j, -m: 1j} if sine else {m: 1, -m: 1}
    for i, row in enumerate(rows):
        lhs, rhs = {}, {}
        for p, a in terms(1, i//2).items():
            for q, b in terms(20, i % 2).items():
                lhs[p+q] = lhs.get(p+q, 0) + a*b
        for j, value in enumerate(row):
            for p, c in terms(19+2*(j//2), j % 2).items():
                rhs[p] = rhs.get(p, 0) + value*c
        assert lhs == rhs


def standing():
    for p, q in [(1, 0), (0, 1), (1j, 0), (0, 1j)]:
        c, s = (p+q)/2, (p-q)/(2j)
        assert c+1j*s == p and c-1j*s == q
    # Rows are twice the ordered real and imaginary parts of c, s.
    rows = [[1, 0, 1, 0], [0, 1, 0, 1], [0, 1, 0, -1], [-1, 0, 1, 0]]
    assert abs(determinant(rows)) == 4


if __name__ == "__main__":
    angular()
    standing()
    print("Angular products and standing-wave transformations verified.")
