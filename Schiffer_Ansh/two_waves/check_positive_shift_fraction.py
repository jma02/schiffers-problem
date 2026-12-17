"""Two contact orders on the same four pairs of punctures."""
from fractions import Fraction as F
for n in range(1,15):
    for a in range(2,25):
        for b in range(a+1,a+10):
            basic = total = 0
            for ell in range(b//(2*n)+1):
                for j in range(n):
                    low = max(a-2*j-2*n*ell,0)
                    high = max(b-2*j-(2*n+1)*ell,0)
                    basic += low
                    total += max(low,high)
                    assert (high-low)<=max(0,b-a-ell)
            assert basic == (a+1)**2//4
            assert 2*(total-basic)<=n*(b-a)*(b-a+1)

for rho in (F(1), F(1,3), F(1,10000)):
    for n in (1,2,17,1000):
        eta = rho/(4*n)
        u = 2-rho*eta/2
        assert u**2+2*n*eta**2<4
        assert u+rho*eta>2
for e in (4,6,10):
    s = F(1,10**e)
    shifts = (-3,-1,0,4,8)
    for shift in shifts:
        t = s/(1+shift*s+s*s)
        y = t-s
        assert abs(y)<=10*s**2
        assert abs(y+shift*s*s)<=70*s**3
        w = 1
        for c in shifts:
            w *= y+c*s*s
        assert abs(w)<=70*18**(len(shifts)-1)*s**(2*len(shifts)+1)
for c in (4,25,100):
    margin = F(1,32*c)
    assert c*2*(4*margin)**2<F(1,2)
print("Positive-fraction weights, finite counts, product orders and absorption passed.")
