"""Rational checks for a-uniform-gap-at-the-seventh-disk-eigenvalue.md.

No Bessel library, floating point values, or external packages.
"""
from fractions import Fraction as F
from itertools import combinations

left, right = F("6.38016189"), F("6.38016190")


def sign(order, x):
    y = x*x/4
    assert 0 <= order and 0 < x <= right
    term = total = F(1)
    for l in range(1, 33):
        term *= -y / (l * (order+l))
        total += term
    assert y < 33*(order+33)
    lower, upper = total-term, total
    assert lower < upper
    if lower > 0:
        return "+"
    assert upper < 0
    return "-"


assert 1 - right**2/(4*11) > 0
for start, reference in [(F(0), "+---+++++++"), (F(3, 5), "---++++++++")]:
    signs = "".join(sign(start+i, right) for i in range(11))
    assert signs == reference
    print("Orders starting at", start, signs)
assert sign(F(3), left) == "+"
assert sign(F(0), F(3)) == "-" and sign(F(0), left) == "+"
print("First order-three root in", left, right)

# The proof by descending derivatives gives j_(3/5,2) > right.
# Only the first radial level can occur for each sector angular mode.
def sector_count(m):
    assert 1 <= m <= 5
    assert F(3, m) >= F(3, 5)
    assert F(3*(m+1), m) > 3
    return sum(F(3*q, m) <= 3 for q in range(1, m+2))


for i, j in combinations(range(6), 2):
    assert sector_count(j-i)+sector_count(6-j+i) == 6


def determinant(a):
    if not a:
        return 1
    return sum((-1)**j * c * determinant([row[:j]+row[j+1:] for row in a[1:]])
               for j, c in enumerate(a[0]) if c)


for omitted in range(6):
    # Set the sixth sector coefficient to zero to fix the additive constant.
    rows = [[int(i == j)-int((i+1) % 6 == j) for j in range(5)]
            for i in range(6) if i != omitted]
    assert abs(determinant(rows)) == 1
print("All 15 two-ray sector counts and six choices of five differences passed")
