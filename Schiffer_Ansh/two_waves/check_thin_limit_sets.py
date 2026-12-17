"""Finite checks for the thin singular set argument."""
from itertools import product
from math import ceil, log

for q,eta,rho,m in [(0.61,0.2,0.78,3),(0.95,0.001,0.997,9),
                    (0.1,0.3,0.81,4),(0.999,0.004,0.85,3)]:
    h=min(-log(q),log(m-1))/2
    K=7/(-log(q)-h)
    tau=0.4/(K*abs(log(eta)))
    L=2*ceil(max(log(2)/h,log(2)/(-2*log(rho)),1))
    assert log(2)/L<h and 2**(1/L)*rho**2<1
    assert 4+K*(h+log(q)) < -2
    assert tau*K*abs(log(eta))<0.5
    for n in range(1,3*L+1):
        count=(n+L-2)//L
        assert count*log(2) <= log(2)+n*h

def reduced(word):
    return all(a!=b for a,b in zip(word,word[1:]))

for L in [2,4,8,10]:
    words=[sum(((1,w)+(1,2)*(L//2-1) for w in choices),())
           for choices in product([2,3], repeat=6)]
    assert all(reduced(w) for w in words)
    for n in range(1,6*L+1):
        assert len({w[:n] for w in words}) == 2**((n+L-2)//L)
    for w in words:
        for n in range(2,len(w)+1,2):
            prefix=w[:n][::-1]
            assert prefix[-1]==1
            for first in (2,3):
                assert reduced(prefix+(first,))
                assert reduced((first,)+w)
print("Thin set exponents, cylinder counts and no-cancellation prefixes passed.")
