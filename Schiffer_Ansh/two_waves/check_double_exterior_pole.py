"""Algebra and explicit univalence margins for the double-pole theorem."""
from fractions import Fraction as F
from math import log

def pole_weight(orders):
    return sum(F(m-1,2) for m in orders)

for n in range(1, 50):
    assert pole_weight([2]+[1]*n) == F(1,2)
    assert pole_weight([2,2]+[1]*n) == pole_weight([3]+[1]*n) == 1
    for j in range(1, 20):
        a = F(j,20)
        b = 1 - min((1-a)/2, F(1,2*n))
        assert a < b < 1 and 1-b < F(1,n) and 1-b < 1-a

    # A family on |w|>=1 with poles p_j=1/(j+2), j=0,...,n.
    # Double coefficient 1/64 and simple coefficients 1/(16*(n+1)).
    # Bound |(f(w)-f(v))/(w-v)-1| via both reciprocal distances.
    poles = [F(1,j+2) for j in range(n+1)]
    distortion = 2*F(1,64)/(1-poles[0])**3 + sum(
        F(1,16*(n+1))/(1-p)**2 for p in poles)
    assert distortion <= F(1,2)
    assert len(set(poles)) == n+1

for h in range(20):
    for t in range(20):
        for v in range(20):
            excess = max(0,v-max(h,t))
            assert v <= excess+t+min(v,h)
assert log(3)>1  # Concavity of squared log above 3.
print("Pole counts, chart losses, univalence and angular cutoff bounds passed.")
