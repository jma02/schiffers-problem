"""Exact scale checks for the unequal center pole argument."""
from fractions import Fraction as F
from math import isclose

for m in range(2,101):
    rho=F(m+1,2*m)
    D=rho/(1-rho)
    assert D==F(m+1,m-1)
    assert 2*rho-1==F(1,m)
    for j in range(1,51):
        q=F(1,m)+(1-F(1,m))*F(j,51)
        c=(1-q)/(1+q)
        a=(c+1/D)/2
        b=(D*a+1)/2
        assert 0<c<a<1/D
        assert D*a<b<1 and rho*(1+a)<1
        assert m*(2*rho-1)==1 and (1-c)/(1+c)==q
    # Decay t/(2*sigma) removed from the negative exponent.
    # Optimize t^rho - t/(2*sigma).
    r=float(rho)
    for sigma in [0.2,1.0,4.,64.]:
        critical=(2*sigma*r)**(1/(1-r))
        def score(t):
            return t**r-t/(2*sigma)
        assert isclose(score(critical),(1-r)*(2*r)**float(D)*sigma**float(D))
        for factor in [1.e-4,0.5,1.5,1.e4]:
            assert score(critical*factor)<score(critical)
print("Pole conversion, scale intervals and transform exponent passed.")
