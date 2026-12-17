"""Exact sample recursions for the two-boundary-coordinate argument."""
from math import factorial, comb
from fractions import Fraction as F

# Transport along a straight path of length one with axis data w^m.
for m in range(8):
    value = F(1)
    for j in range(1, 16):
        value *= F(-3, m+j)
        assert value == F((-3)**j * factorial(m), factorial(m+j))
        assert abs(value / factorial(j)) <= F(3**j, factorial(j)**2)

# Taylor coefficients of a real row with p=3 from its two conjugate axes.
a = {(0,0): F(0)}
for j in range(1, 20):
    a[j,0] = a[0,j] = F((-3)**j, factorial(j)**2)
for j in range(1, 20):
    for l in range(1, 20):
        a[j,l] = -3*a[j-1,l-1]/(j*l)
for (j,l),v in a.items():
    assert v == a[l,j]
    if j and l:
        assert v*j*l == -3*a[j-1,l-1]

# Imaginary part of (x+i*y)^h with horizontal tangent, y=x*v.
for h in range(1, 30):
    coeff = [comb(h,j)*(1j**j).imag for j in range(h+1)]
    assert coeff[0] == 0 and coeff[1] == h
    for j in range(h-1):
        assert (h-j)*(h-j-1)*coeff[j]+(j+2)*(j+1)*coeff[j+2] == 0
print("Transport, double-series recursion and tangent checks passed.")
