"""Estimate three pure derivative interpolation budgets before the Arb certificate."""
import importlib.util
from pathlib import Path
import math
import numpy as np
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("co",here/"cubic-corotating-sectors.py")
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
p=c.p

def derivative(n,j,base):
    nu=n-.5
    factor=abs(math.prod(nu-i for i in range(j)))*(base/2)**j
    ns=n+.5
    moment=math.prod(ns+i for i in range(j))
    term=moment
    out=term
    power=max(0,math.ceil((nu-j)/2))
    for k in range(1,power+1):
        term*=((power-k+1)/k)*(base/2)**2*(ns+j+2*k-2)*(ns+j+2*k-1)
        out+=term
    return factor*out

def main():
    mm=np.arange(-100,101)
    w=np.exp(2j*np.pi*np.arange(1024)/1024)
    a=np.fft.fft(p.base.near_scatter(2.7*w,p.src,p.coeff),axis=0)[mm%len(w)]/len(w)
    bas=p.base.m.hankels([2.7],100)[0]
    q=1/(16*2.7); amp=abs(a)
    # High angular orders at the FFT roundoff floor may be discarded by a
    # direct bound in value. Keeping their artificial derivatives would
    # severely overestimate the radial interpolation budget.
    for degree in (6,8,10,12):
        ramp=np.sum(amp,axis=1)*np.sqrt(2/np.pi)/abs(bas[abs(mm)])
        m=np.array([sum(ramp[i]*derivative(abs(n),j,q) for i,n in enumerate(mm)) for j in range(degree+1)])
        def square(z,n):
            return sum(math.comb(n,j)*z[j]*z[n-j] for j in range(n+1))
        mr=q*(square(m,degree)+degree*square(m,degree-1))
        L=degree//2
        product=math.prod((z+.5)**2 for z in range(L))/math.factorial(degree)
        err=lambda grid:product*mr/grid**degree
        print("degree",degree,"radial at n=64,128,256,512",*[f"{err(k):.6g}" for k in (64,128,256,512)])
        for qs in (mm[:,None],mm[:,None]-p.modes[None,:]):
            ang=np.array([np.sum(amp*abs(qs.astype(float))**j) for j in range(degree+1)])
            print("angle at 256,512,1024",*[f"{product*square(ang,degree)*(2*np.pi/k)**degree:.5g}" for k in (256,512,1024)])
    print("anchor l1",np.sum(amp), "outside 75 both",np.sum(amp[(np.abs(mm[:,None])>75)|(np.abs(mm[:,None]-p.modes[None,:])>75)]))

if __name__=="__main__":
    main()
