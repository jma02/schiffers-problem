"""Numerical checks of the Airy limit, residue and real disk zeros.
Requires mpmath, numpy and python-flint. These are tests, not enclosures.
"""
from mpmath import mp
import numpy as np
from flint import arb, acb, ctx
mp.dps=65
a=mp.root(2,3)*mp.exp(2j*mp.pi/3)
root=mp.airyaizero(1)/a
for b in (40,120,360):
    T=mp.root(b,3)
    f=lambda z: mp.hankel1(z,b)
    v=mp.findroot(f,b+root*T)
    err=abs((v-b)/T-root)
    u=mp.conj(a)
    test=T*mp.hankel2(v,b)/(-2*u*mp.airyai(u*root))
    print("b",b,"order",mp.nstr(v,10),"Airy errors",
          mp.nstr(err,4),mp.nstr(abs(test-1),4))
    assert err<mp.mpf("0.13") and abs(test-1)<mp.mpf("0.2")
    if b!=120:
        continue
    H={n:f(n) for n in range(b-80,b+81)}
    for t0,D in [("0.56",4),("1.35",8)]:
        # Numerical product with the kernel after analytic cancellation.
        t=mp.mpf(t0)
        phase=mp.mpf("0.8")
        W=lambda x: mp.exp(-(x-b)**2/(D*T))
        series=mp.mpc(0)
        for n in (range(b-58,b+59) if D==4 else range(b-80,b+81)):
            G=-2j*(-mp.j)**n/(mp.pi*b*H[n])
            coeff=mp.re(mp.exp(1j*phase)*G)
            series+=mp.exp(1j*(t+mp.pi/2)*n)*coeff*W(n)*abs(H[n])**2/(n-v)
        residue=(1j/(mp.pi*b))*mp.exp(1j*phase)*mp.hankel2(v,b)*W(v)*(
            2j*mp.pi*mp.exp(1j*t*v)/mp.expm1(2j*mp.pi*v))
        print("Residue relative error",mp.nstr(abs(1-series/residue),5))
        if D==8:
            assert abs(1-series/residue)<mp.mpf("0.000001")

# Real angular counts on a fine mesh, separately for light and shadow.
ctx.prec=2400
d=2*((arb(17).sqrt()-1)/8).asin()
fraction=(2*d.sin()+2*(d/2).cos()+arb.pi()-d)/(2*arb.pi())
print("Maximum acute-angle fraction",fraction.str(16))
assert fraction<arb("0.895")
N=2**16
for b in (60,120,240,480):
    x=arb(b)
    v=np.zeros(N,dtype=complex)
    for m in range(2*b+20):
        H=acb(x.bessel_j(m),x.bessel_y(m))
        v[m]=v[-m]=complex((-2j)*(-1j)**m/H)
    g=np.fft.ifft(v)*N
    print("b",b)
    for phase in (0.0,0.91,1.41):
        u=(np.exp(1j*phase)*g).real
        edges=(np.arange(N)+.5)*2*np.pi/N
        signs=u*np.roll(u,-1)<0
        lit=np.count_nonzero(signs & (np.cos(edges)>0))
        dark=np.count_nonzero(signs)-lit
        print("phase",phase,"lit, shadow",lit,dark,"fraction",(lit+dark)/(2*b))
        assert abs(lit-2*b/np.pi)<7 and abs(dark-b)<16
