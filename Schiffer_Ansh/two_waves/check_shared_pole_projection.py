"""Paths avoiding shared pole projections and convolution change of variable."""
from fractions import Fraction as F
from itertools import product
from math import factorial

def walk(seq):
    stack = []
    for x in seq:
        if stack and x==stack[-1]:
            stack.pop()
        else:
            stack.append(x)
        yield tuple(stack)

# The example, including the closed-exterior Lipschitz estimate.
n = 16
t = F(3)
poles = set()
for j in range(n):
    t = 6+1/(1/t-6)
    assert 5 < t < 6 and t not in poles
    poles.add(t)
    u = t
    for h in range(j+1):
        u = 1/(6+1/(u-6))
    assert u==3
assert len(poles)==n
assert sum(F(1,100*n)/(x-5)**2 for x in poles)<1
marks = {(1,2)*j for j in range(1,n+1)}
for old in product((1,2,3),repeat=7):
    assert not marks.intersection(walk((2,1)*(n+4)+old))

# Convolution of divided powers along a nonlinear polynomial parametrization.
# Integrate exactly by polynomial arithmetic on [0,1].
def mul(u,v):
    w = [F(0)]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            w[i+j] += x*y
    return w

def power(u,n):
    p = [F(1)]
    for _ in range(n):
        p = mul(p,u)
    return p

# D(s)=2s+s^2, D(1)=3. The identity is polynomial and extends
# to complex coefficients by the same antiderivative calculation.
for a,b in product(range(6),repeat=2):
    coeff = mul(mul(power([3,-2,-1],a),power([0,2,1],b)),[2,2])
    lhs = sum(F(c,j+1) for j,c in enumerate(coeff))
    rhs = F(3**(a+b+1)*factorial(a)*factorial(b),factorial(a+b+1))
    assert lhs==rhs
print("Shared pole example, all length-seven old walks, and power convolutions passed.")
