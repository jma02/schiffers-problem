"""Elementary checks for comparison on the double. Standard library."""
from itertools import combinations, product
from fractions import Fraction as F

# In (9) B_j = -conj(A_j). Test two real-linearly independent rows.
for x,y,u,v in product(range(-2,3),repeat=4):
    c, d = complex(x,y), complex(u,v)
    assert all((a*c-a.conjugate()*d).real == 0 for a in [2j,3+4j]) == (c == d.conjugate())
    # Solving the two first-order axial equations (10).
    plus, minus = 4j*c+d, -4j*c+d
    assert (plus+minus)/2 == d and (plus-minus)/(4j) == 2*c
    values = {1+2j, 1+2j, -2j, 3, 4+5j}
    assert ({w+c for w in values} <= values) == (c==0)

# The condition on order in the second construction has room for every
# fixed finite number n of possible shifts. Values here test a choice.
for n in range(1,200):
    eta = F(1,4*n)
    assert n*(2+eta)**2 < 2*(2*n+1)
for N in [F(0), F(1,10), F(333,1000)]:
    assert 6*N < 2 and 3*N < 1
assert 3*F(1,3)==1

circles = [(101j,100),(-101j,100),(175,100),(58,15)]
assert {(c.conjugate(),r) for c,r in circles} == set(circles)
assert len({(c.real,abs(c.imag)) for c,r in circles}) == 3
for (c,r),(d,s) in combinations(circles,2):
    assert (c.real-d.real)**2+(c.imag-d.imag)**2 > (r+s)**2
old = [(0,100),(202,100),(101+175j,100),(101+58j,15)]
assert [(-1j*(c-101),r) for c,r in old] == circles
print("Two signs, finite translations, order and moment margins, symmetric disk geometry passed.")
