"""Checks for counting from the lifted auxiliary puncture."""
from itertools import product
from math import log1p, atan, pi
from fractions import Fraction as F


# Green kernel divided by a half-plane Poisson interval integral.
for h,x,t,v in product((1/256,1/32,1/4,1), (0,0.1,0.7,1),
                       (-2,0,0.004,0.1,0.67,1,5), (1/4096,1/15,1,4,20)):
    sep = ((t-x)**2+(v-h)**2)/(v*h)
    if sep<0.02:
        continue
    g = log1p(4/sep)/2
    mass = (atan((x+h-t)/v)-atan((x-h-t)/v))/pi
    assert 0 < g < 700*mass
    if t==0 and v==4:
        assert g>0.1*h

for shift in (0,2,5,70):
    intervals = [(x+shift,h) for h in (5,4,3,2,1) for x in range(-10,17,2)]
    selected = []
    for x,h in intervals:
        if all(abs(x-y)>r+h for y,r in selected):
            selected.append((x,h))
    for x,h in intervals:
        assert any(abs(x-y)+h<=3*r for y,r in selected)

for m in (3,4,5):
    for d in range(1,6):
        words = [w for w in product(range(m),repeat=d)
                 if all(x!=y for x,y in zip(w,w[1:]))]
        assert len(words)==m*(m-1)**(d-1)
        marks = [w+((w[-1]+1)%m,) for w in words[1:]]
        assert all(words[0]!=w[:d] for w in marks)

for L in range(10,401):
    threshold = 12*L//5
    assert 2*L-threshold<=-F(2,10)*L
    assert -F(1,10)*F(19,20)+F(1,20)<0
print("Green and Poisson comparisons, interval cover, depth counts and mean loss passed.")
