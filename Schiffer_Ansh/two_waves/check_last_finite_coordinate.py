"""Finite coefficient checks for the final integral and the two sign comparisons."""
from fractions import Fraction as F
from math import comb, factorial
# Formal x = 1/S. Expand each monomial of the derivative at S-t.
# Check the first two surviving moments, including a possible constant displacement.
p,y,g,a = F(5,7), F(-8,3), F(11,4), F(7,2)
for m in range(2,34,2):
    for D in [F(-8), F(0), F(7,5)]:
        parts = []
        for sign in [-1,1]:
            # Raw monomials (x power, t power, coefficient). Terms of J_s
            # after the first have order >= 2*m once Y' is included.
            raw = []
            for j in range(4):
                for power,coef in [(-1,a),(0,D)]:
                    raw.append((m+1+j+power,j,p*m*y*coef*comb(m+j,j)))
            def at(q):
                return sum(c*factorial(j)/(sign*g)**(j+1)
                           for deg,j,c in raw if deg==q)
            assert at(m)==p*m*y*a/(sign*g)
            assert at(m+1)==p*m*y*(D/(sign*g)+(m+1)*a/g**2)
            parts.append((at(m),at(m+1)))
        assert sum(v[0] for v in parts)==0
        assert sum(v[1] for v in parts)==2*p*m*(m+1)*y*a/g**2 != 0
        assert 2*m>=m+2
    # Arbitrary sign-independent series at the preceding stage.
    for j in range(1,m+2):
        assert sum(F(1,s**j) for s in [1,-1]) == (2 if j%2==0 else 0)
    vals=[]
    for alpha,ell in [(g/a,F(2,3)),(3*g/a,F(11,5))]:
        beta=-p/alpha
        av=sum((ell+s*m*p*y/alpha-s*beta*y)/(s*alpha)
               for s in (-1,1))/2
        assert av==(m+1)*p*y/alpha**2
        vals.append(av)
    assert vals[0]!=vals[1]

# At a sine zero Phi_(1/2-j) / cos(x) is a rational polynomial
# in -x^2/4 with constant term 1 for every j >= 1.
prev,cur = [F(0)],[F(1)]
for j in range(1,40):
    mu=F(1,2)-j
    nxt=cur+[F(0)]
    for h,c in enumerate(prev):
        nxt[h+1]+=c/(mu*(mu+1))
    assert nxt[0]==1
    prev,cur=cur,nxt
print("Half-order recurrence, two sign moments, odd residual and phase comparison passed.")
