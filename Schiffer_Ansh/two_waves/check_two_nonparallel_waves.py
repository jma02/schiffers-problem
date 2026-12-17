"""Exact finite checks for two nonparallel directions and reflected poles."""
from fractions import Fraction as F
from itertools import product

a, r = F(1,4), F(1,16)
assert r/(1-a)**2 == F(1,9)
assert 1-r/a**2 == 0
assert 1/a == 4 and min(abs(1/a-c) for c in (0,6)) == 2
for n in range(1, 500):
    b = 12*n//5
    count = sum(b-2*j for j in range((b+1)//2))
    assert count == (b+1)**2//4
    for g in (1, 2, 8, 30, 100):
        if n >= 10*g:
            assert 2*count < (2*n+1-g)**2
            assert b > 2*n

# Solve the real comparison for the shift, testing both starting halves.
for first, second in product((1,1j,3+4j,-1j), repeat=2):
    if (first/second).imag == 0:
        continue
    for delta in (0,2,3+7j,-2j):
        for a1,a2 in ((first,second),(-first.conjugate(),-second.conjugate())):
            u,v = a1.real,-a1.imag
            w,x = a2.real,-a2.imag
            y,z = [(a.conjugate()*delta).real for a in (a1,a2)]
            assert ((x*y-v*z)+1j*(u*z-w*y))/(u*x-v*w)==delta.conjugate()
    # Equal norms give a unit ratio and the reciprocal when the half changes.
    if abs(first)==abs(second):
        assert (first/second)**2 != 1
        assert (first.conjugate()/second.conjugate())**2 == (second/first)**2
print("Critical disk center, diagonal dimension count and signed comparisons passed.")
