"""Deterministic arithmetic checks for every-finite-disk-array.md.

These verify dimension counts, covering indices and sample Laurent coefficients.
The analytic part of the proof is independent of this program.
"""
from itertools import product
from fractions import Fraction as F

# Local jet count at the two pairs of punctures.
for genus in range(1, 251):
    L = 10 * (genus + 1)
    H = 12 * (genus + 1)
    total = 2 * sum(H - 2 * j for j in range(H // 2))
    assert total == 12 * (genus + 1) * (6 * (genus + 1) + 1)
    assert total < (L + 1 - genus) ** 2
    assert L - H < 0
    if genus <= 12:
        assert total == 2 * sum(i + 2 * j < H for i in range(H) for j in range(H))

def index(word):
    return sum((-1) ** h for h, letter in enumerate(word) if letter == 0)

def reduce_word(word):
    answer = []
    for letter in word:
        if answer and answer[-1] == letter:
            answer.pop()
        else:
            answer.append(letter)
    return tuple(answer)

for size in range(9):
    for word in product(range(3), repeat=size):
        assert index(word) == index(reduce_word(word))
        for turns in (1, 3, 7):
            assert index(reduce_word((0, 1) * turns + word)) == turns + index(word)
for m in range(2, 101):
    assert {index((0, 1) * j) % m for j in range(m)} == set(range(m))

# Gaussian rational arithmetic for genuinely complex centers.
def plus(a, b):
    return a[0] + b[0], a[1] + b[1]

def negative(a):
    return -a[0], -a[1]

def conjugate(a):
    return a[0], -a[1]

def times(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]

def size2(a):
    return a[0] ** 2 + a[1] ** 2

def inverse(a):
    scale = size2(a)
    return a[0] / scale, -a[1] / scale

zero, one = (F(0), F(0)), (F(1), F(0))
centers = [(F(x), F(y)) for x, y in [(1, 2), (8, -3), (-4, -5)]]
radii = [F(2), F(2), F(3, 2)]
assert all(size2(plus(centers[i], negative(centers[j]))) > (radii[i] + radii[j])**2
           for i in range(3) for j in range(i))
directions = [(F(1), F(0)), (F(3, 5), F(4, 5))]
assert all(size2(d) == 1 for d in directions)
ratios = [times(d, d) for d in directions]
assert ratios[0] != ratios[1]

def check(word):
    # Independently compose the fractional linear matrices, extracting v
    # from minus the determinant divided by the squared lower left entry.
    A, B, C, D = one, zero, zero, one
    for j, letter in enumerate(word):
        source = centers[letter] if j % 2 == 0 else conjugate(centers[letter])
        target = conjugate(source)
        r2 = radii[letter] ** 2, F(0)
        entry = plus(r2, negative(times(source, target)))
        A, B, C, D = (plus(times(target, A), times(entry, C)),
                      plus(times(target, B), times(entry, D)),
                      plus(A, negative(times(source, C))),
                      plus(B, negative(times(source, D))))
        if j == 0:
            u, v = target, r2
            first = v
        else:
            recip = inverse(plus(u, negative(source)))
            old = size2(v)
            u = plus(target, times(r2, recip))
            v = negative(times(times(v, r2), times(recip, recip)))
            assert 0 < size2(v) < old
        det = plus(times(A, D), negative(times(B, C)))
        assert u == times(A, inverse(C))
        assert v == times(negative(det), inverse(times(C, C)))
    # Compatibility of the two coefficients in (9).
    predictions = [times(r, plus(v, negative(first))) for r in ratios]
    assert (predictions[0] == predictions[1]) == (len(word) == 1)

words = 0
for length in (1, 3, 5, 7):
    for word in product(range(3), repeat=length):
        if all(a != b for a, b in zip(word, word[1:])):
            check(word)
            words += 1
print("Checked 250 genera, 9841 walks, 99 finite covers and", words, "odd reduced lists.")
