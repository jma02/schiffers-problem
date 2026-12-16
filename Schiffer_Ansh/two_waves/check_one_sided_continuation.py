"""Checks for one-sided continuation in elliptic coordinates. Needs mpmath."""
from mpmath import mp
import cmath
import math

mp.dps = 85
# Continued incoming and outgoing kernels at different bounded source points.
# Their arguments have opposite exponential factors relative to the same root.
for X in (6, 8, 10):
    for Y in (-0.93, 0.17, 0.93):
        L = X+mp.j*Y
        a = mp.mpf("1.34")
        r0 = a*mp.exp(L/2)/2
        u = mp.exp(L/2+mp.mpc("0.27","1.7"))
        v = mp.exp(L)/u
        z, w = (a*(s+1/s)/2 for s in (u,v))
        def argument(b):
            return mp.sqrt((z-b)*(w-mp.conj(b)))
        r, t = argument(1.3-0.6j), argument(-0.8+0.4j)
        assert max(abs(r-r0),abs(t-r0)) < 3
        plus, minus = mp.hankel1(0,r), mp.hankel2(0,t)
        assert abs(plus*minus) < 40*mp.exp(-X/2)
        asymptotic = 2*mp.exp(mp.j*(r-t))/(mp.pi*mp.sqrt(r*t))
        assert abs(plus*minus/asymptotic-1) < 2/abs(r0)
        assert abs(mp.exp(abs(mp.log(abs(v))))/abs(u) -
                   max(mp.exp(X)/abs(u)**2,mp.exp(-X))) < mp.mpf("1e-70")

# Example sin(2*pi*u)=sin(2*pi*L) contains the sheets u=n+L, n integer.
# Test the analytic sum and the differentiated cutoff error on a disk.
def cutoff_error(L,A):
    F = 0j
    error = 0j
    for n in range(-2*A-2,2*A+3):
        u = n+L
        t = abs(u)/A
        if t <= 1:
            F += 1/u**2
        elif t < 2:
            p = t-1
            F += (1-3*p**2+2*p**3)/u**2
            error += 6*p*(p-1)*u/(2*A*abs(u)*u**2)
    return F,error


for L in (0.3+0.1j,-0.61+0.18j,0.4j):
    for A in (32,128,512):
        F, error = cutoff_error(L,A)
        expected = (math.pi/cmath.sin(math.pi*L))**2
        assert abs(F-expected) < 4/A
        assert abs(error) < 6/A**2
print("Green products, sectors and inverse-square cutoff passed")
