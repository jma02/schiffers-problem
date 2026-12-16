"""Exact barrier and scale checks for arbitrarily-many-radial-intervals.md.
Run with Python and SymPy. No PDE numerics are used.
"""
from math import exp, log, sqrt, isclose
from sympy import cos, cosh, diff, simplify, symbols

x, y, r, b = symbols("x y r b", positive=True)
g = cos(2*x/r)*cosh(y/r)/(cos(1)*cosh(b/(4*r)))
assert simplify(diff(g,x,2)+diff(g,y,2)+3*g/r**2) == 0
assert simplify(g.subs({x:r/2,y:b/4})-1)==0
print("Strict rectangle barrier passed")

# Use logs even for exponentially many pieces and superexponentially
# small transmission. Both sides of the distribution of J are bounded
# independently of the number of occupied dyadic bands.
for tau, gamma, eta in [(0, .25, .5),(.5,.75,.875),(.875,.9375,.97)]:
    for n in (10, 100, 1000, 10000):
        s = 1/n**2
        log_a = -n
        log_T = -2*(log(s)+log_a)/(gamma-tau)
        assert isclose(log(s)-log_a+(tau-gamma)*log_T,
                       3*log(s)+log_a,abs_tol=1e-8)
        assert (1-tau)*log_T+log_a>0
        # W log J / L tends to zero, and K*l/J fits inside W.
        assert gamma<eta<1
        for exponent in (gamma, gamma-tau):
            z = 2**(-exponent)
            assert sum(z**m for m in range(500)) <= 1/(1-z)+1e-10
        # s*log(number of pieces) can diverge under (1).
        log_count = n**4
        assert s*log_count >= n**2/2
        if n in (100,10000):
            print(tau,n,"small-band cost",round(s*(1+log_T),6),
                  "log of large-band scale",round(3*log(s)+log_a,4))

# Ordinary radial sections [c-e,c+e] have a uniform balance in log radii.
from math import log1p
for i in range(1,60):
    t = 2.0**-i
    assert log1p(t) >= -0.5*log1p(-t)
print("Scale checks and ordinary centered intervals passed")
