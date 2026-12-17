"""Checks on the tree conventions and coefficient estimates."""
from itertools import product
from fractions import Fraction as F

def words(k,m):
    return [w for w in product(range(m),repeat=k)
            if all(x!=y for x,y in zip(w,w[1:]))]

def cross(i,w):
    if w and w[0]==i:
        return w[1:]
    return (i,)+w

for m in (3,4):
    for a,b,parity in product(range(m),range(m),range(2)):
        assert any(u[0]!=a and u[-1]!=b for u in words(2+parity,m))
    for w in words(5,m):
        for i in range(m):
            assert cross(i,cross(i,w))==w
        for j in range(1,6):
            tile = w[:j][::-1]
            for b in range(1,j+1):
                assert tile[:b][::-1]==w[j-b:j]

# A chain of real unit-circle inversions. The actual tile address must be
# followed backwards when unfolding the physical endpoint.
centers = (0,6,12)
def step(x,i):
    c = centers[i]
    return c+1/(x-c)
for w in words(7,3):
    t = F(3)
    for i in w:
        t = step(t,i)
        assert abs(t-centers[i])<1
    for i in w[::-1]:
        assert abs(t-centers[i])<1
        t = step(t,i)
    assert t==3

q = F(3,4)
for block in range(1,8):
    for j0 in (5,11,29):
        start = j0*block
        assert sum(q**(j//block) for j in range(start,start+block*12)) < block*q**j0/(1-q)
# Different list lengths need separate endpoint control.
assert F(1,4)**7*2**50 > 10**8
print("Cylinder transport, all block positions, inverse lists and tail bounds passed.")
