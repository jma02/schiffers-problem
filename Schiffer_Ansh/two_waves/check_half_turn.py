"""Exact checks of the comparison through a half-turn."""
import sympy as s
from fractions import Fraction

x, y, t, v, T, S = s.symbols("x y t v T S")
a = s.symbols("a")
g = lambda z: z+a+z**2
# Verify the orientation of the two integrations with q nonzero.
U = (T+1)**2*(S+2)**3
q = 6/((T+1)*(S+2))
assert s.simplify(U.diff(T,S)-q*U) == 0
V = lambda i,j: U.subs({T:g(i), S:j})
d = U.diff(T).subs({T:g(t), S:t})
inner = s.integrate(s.cancel(q.subs({T:g(t), S:v})*V(t,v)), (v,t,y))
rhs = V(y,y) + s.integrate(g(t).diff(t)*(d+inner), (t,y,x))
assert s.expand(V(x,y)-rhs) == 0

# Integral of log^+(8l/|r-rj|) over the whole real axis.
r = s.symbols("r", positive=True)
assert 2*s.integrate(-s.log(r),(r,0,1)) == 2
for p in [Fraction(1,2), Fraction(9,10), Fraction(99,100)]:
    nu = (1-p)/2
    assert 1-nu > p

# Without p<1, a flat graph error on the initial sector can grow
# exponentially after the half-turn even with q=0.
bad = T-S-s.exp(-S)
assert bad.diff(T,S) == 0 and bad.subs(T,S+s.exp(-S)) == 0
for n in [5, 10, 100]:
    assert abs(bad.subs({T:n,S:n})) < 1
    assert abs(bad.subs({T:-n,S:-n})) > 1
print("Mixed equation, radial loss, exponent gap and order-one countertest passed.")
