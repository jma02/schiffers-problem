"""Exact finite checks of the separated spectra used by the phase trial examples."""
from itertools import product
from math import isqrt


def gaussian_product(z, w):
    return (z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0])


def gaussian_power(z, exponent):
    result = (1, 0)
    for _ in range(exponent):
        result = gaussian_product(result, z)
    return result


def distinct_resonant_axial_modes(exponent):
    assert exponent % 2 == 1
    modes = set()
    for j in range(exponent+1):
        z = gaussian_product(gaussian_power((2, 1), j),
                             gaussian_power((2, -1), exponent-j))
        m, n = abs(z[0]), abs(z[1])
        assert m > 0 and m % 2 == 0 and n % 2 == 1
        assert m*m+n*n+1 == 5**exponent+1
        modes.add(m)
    assert len(modes) == (exponent+1)//2
    assert max(modes) <= isqrt(5**exponent+1)
    return sorted(modes)


# 3 times squared frequencies for the box with coordinate weights 1, 8/3, 8/3.
below, at = [], []
for p, q, r in product(range(1, 5), repeat=3):
    scaled = 3*p*p+8*q*q+8*r*r
    if scaled < 43:
        below.append((p, q, r))
    if scaled == 43:
        at.append((p, q, r))
assert min(3*5**2, 8*5**2) > 43
assert set(below) == {(1, 1, 1), (2, 1, 1)}
assert set(at) == {(3, 1, 1), (1, 2, 1), (1, 1, 2)}
print("Two subcritical modes and exactly three crossing modes in the rectangular box.")

for L in (3, 5, 7, 9, 15):
    modes = distinct_resonant_axial_modes(L)
    print(f"L={L} gives {len(modes)} distinct resonant axial coordinates {modes}.")
