"""Checks of the one-wave sector and diagonal arguments. Requires mpmath."""
from math import pi, remainder
from mpmath import mp
mp.dps = 80
for d in (2,3,4,5,12,35):
    half=pi/(2*d)+pi/(16*d)
    assert pi-2*half>pi/4
    # Rotate the entire enlarged sector inside a given open semicircle.
    # Sample all relative angles with the worst rotation distance pi/8.
    for j in range(1024):
        shift=remainder(j*2*pi/1024,2*pi)
        h=max(-.865*pi,min(.865*pi,shift))
        assert abs(shift-h)+half < pi/2
print("Strip and sector checks passed")
mp_pi=mp.pi
a=mp.mpf("2.79")
for sign in [-1,1]:
    s=lambda x: mp.asinh(x/a)-sign*mp.j*mp_pi/2
    Z=lambda z: a*mp.cosh(z)
    for x in [mp.mpf(1),mp.mpf(10),mp.mpf("1e4")]:
        assert abs(Z(s(x))+mp.j*sign*x)<mp.mpf("1e-70")
        assert abs(Z(-s(x))+mp.j*sign*x)<mp.mpf("1e-70")
        assert abs(mp.diff(s,x)-1/mp.sqrt(a*a+x*x))<mp.mpf("1e-75")
        # Even plane and both derivatives, beta=0.
        T=lambda z,w: mp.exp(mp.j*sign*(Z(z)+Z(w))/2)
        F=lambda r,t: T(s(r),-s(t))
        assert abs(F(x,x)/mp.exp(x)-1)<mp.mpf("1e-70")
        assert abs(mp.diff(F,(x,x),(1,1))/F(x,x)-mp.mpf(".25"))<mp.mpf("1e-70")
        assert abs((mp.diff(F,(x,x),(1,0))-mp.diff(F,(x,x),(0,1)))/F(x,x))<mp.mpf("1e-70")
    for t0 in ("1e-12","1e-5","0.05","0.5","6"):
        t=mp.mpf(t0)
        m=mp.exp(2*t)
        r=a*mp.sinh(2*t+mp.asinh(3/a))
        assert abs(s(r)-s(3)-2*t)<mp.mpf("1e-65")
        gap=(mp.sqrt(m)-1)**2/2
        add=gap/(2*(m+1))
        p,q=1/(2*mp.sqrt(m))+add,mp.sqrt(m)/2+add
        assert p*q>mp.mpf(".25") and p+q>1 and m*p+q<(m+1)/2
        h=(p+q+1)/4
        eps=h-1/mp.mpf(2)
        K=2/(2*h-eps)
        assert 1/h<K<4*h and 2*h<p+q
        if sign==1:
            print("ellipse x",t0,"remaining exponent margin",mp.nstr((m+1)/2-m*p-q,8))
print("Diagonal and two-weight checks passed")
