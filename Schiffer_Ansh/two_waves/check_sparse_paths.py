"""Finite checks of the path estimate and an example with a double pole."""
from math import exp, sqrt, tanh, sin
from itertools import product


def reduce_word(word):
    stack = []
    for c in word:
        if stack and stack[-1] == c:
            stack.pop()
        else:
            stack.append(c)
    return tuple(stack)


for seq in product(range(3), repeat=7):
    visited = [reduce_word(seq[:j]) for j in range(8)]
    for a in range(8):
        for b in range(a+1,8):
            word = reduce_word(seq[a:b])
            assert word == reduce_word(visited[a][::-1]+visited[b])
            # Every intermediate tile of the simple path occurs, in order.
            i = a
            for t in range(1,len(word)+1):
                nxt = reduce_word(visited[a]+word[:t])
                i = visited.index(nxt,i+1,b+1)

for a in range(31):
    for gap in (1,2,5,12):
        # Stable formulas for the radial difference and (1-r).
        x,y = exp(-a),exp(-a-gap)
        delta = 2*(x-y)/((1+x)*(1+y))
        ra,rb = tanh(a/2),tanh((a+gap)/2)
        density = delta*(ra+rb)/(delta**2+4*ra*rb*sin(x/2)**2)
        assert density*x>0.1
        # Poisson kernel for the shadow on the unit circle.
        shadow = (2*x/(1+x))*(1+ra)/((2*x/(1+x))**2+4*ra*sin(x/2)**2)
        assert shadow*x>0.1

# Unit disks about 0,6,12. The alternating 0,6 reflection sequence
# converges to the small fixed point t of I_0 I_6.
t = 3-sqrt(8)
assert abs(1/(6+1/(t-6))-t)<1.e-14
assert 0<t<1
delta = 1-t
assert 2/100/delta**3 < 1
# f(z)=z+0.01/(z-t)^2, values at successively reflected exterior points.
x = 3.
last = 0.
for i in range(4):
    x = 1/(6+1/(x-6))
    assert x>t
    val = x+0.01/(x-t)**2
    assert val>100*last
    last = val
print("Tree reductions, angular densities and the alternating double pole passed.")
