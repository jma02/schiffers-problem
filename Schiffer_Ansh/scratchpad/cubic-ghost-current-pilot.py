"""Explore the zero-integral current test for a detached Dirichlet ghost."""
import importlib.util
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("co",here/"cubic-exterior-modal-pilot.py")
p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)
step=.025
sv=np.arange(step/2,10,step);yv=np.arange(-2.7+step/2,2.7,step)
grid=(sv[:,None]+1j*yv).ravel()
wall=p.base.m.frame(32768)
order=np.argsort(np.angle(wall))
angle=np.angle(wall[order]);wallr=abs(wall[order])
k=16
dd=.002
xs=np.arange(1,int(210/dd))*dd
h0=p.base.m.kernel(xs)
h1=.25j*(p.base.m.bessel("j1",xs)+1j*p.base.m.bessel("y1",xs))
quota=2*np.pi*2.4048255577**2/k**2

def evaluate(alpha):
    d=np.exp(1j*alpha)
    z=grid*d
    wr=np.interp(np.angle(z),angle,wallr,period=2*np.pi)
    region=(abs(z)>wr)&((abs(z)<2.7)|(abs(grid.imag)<2.1))
    zz=z[region];xy=grid[region]
    cc=p.coeff@np.exp(-1j*p.modes*alpha)
    along=[];cross=[];energy=[];mass=[]
    for j in range(0,len(zz),256):
        sl=slice(j,j+256)
        rz=zz[sl,None]-p.src
        rr=abs(rz);x=16*rr/dd-1;i=x.astype(int);t=x-i
        a=1-t
        w0=a*a*(1+2*t);w1=t*t*(1+2*a);v0=t*a*a*dd;v1=-t*t*a*dd
        P=w0*h0[i]+w1*h0[i+1]-v0*h1[i]-v1*h1[i+1]
        hp0=h0[i]-h1[i]/xs[i];hp1=h0[i+1]-h1[i+1]/xs[i+1]
        R=-16*(w0*h1[i]+w1*h1[i+1]+v0*hp0+v1*hp1)
        inc=np.exp(16j*xy[sl].real);U=inc-P@cc
        e=rz*np.conj(d)/rr
        us=16j*inc-(R*e.real)@cc;uy=-(R*e.imag)@cc
        along.extend(np.imag(np.conj(U)*us));cross.extend(np.imag(np.conj(U)*uy))
        energy.extend((abs(us)**2+abs(uy)**2-k**2*abs(U)**2)/k)
        mass.extend((abs(us)**2+abs(uy)**2+k**2*abs(U)**2)/k)
    along=np.array(along);cross=np.array(cross);energy=np.array(energy);mass=np.array(mass)
    def measure(cur):
        vals=np.sort(cur);n=max(np.count_nonzero(vals<=0),int(np.ceil(quota/step**2)))
        return np.count_nonzero(vals<=0)*step**2,-sum(vals[vals<0])*step**2,sum(vals[:n])*step**2
    basic=measure(along)
    # Each directional derivative of a real test potential has the same
    # zero-integral property. Try simple transverse tilts before summing.
    cov=xy.imag
    alt=max((measure(along+a*cov*cross)[2],a) for a in np.arange(-1,1.1,.1))
    weights=np.array([.02,.05,.1,.2,.3,.4,.5,.65,.8,1.])
    en=max((measure(along+val*energy)[2],val) for val in weights)
    point=max((min(along+val*energy),val) for val in weights)
    lo=max(-along[energy>0]/energy[energy>0]);hi=min(-along[energy<0]/energy[energy<0])
    normalized=max((min((along+val*energy)/mass),val) for val in np.arange(.005,1.005,.005))
    return tuple(float(z) for z in (*basic,*alt,*en,*point,lo,hi,*normalized))

if __name__=="__main__":
    result=[]
    for a in np.arange(0,2*np.pi,np.pi/8):
        stats=evaluate(a);result.append((a,*stats))
        print("alpha",round(a,4),*(f"{x:.4g}" for x in stats),flush=True)
    np.savetxt(here/"cubic-ghost-current-pilot-results.csv",result,delimiter=",",
               header="alpha,negative_area,negative_mass,minimum_area_integral,best_tilted_integral,best_tilt,best_energy_integral,best_energy_weight,best_pointwise,best_point_weight,minimum_feasible_b,maximum_feasible_b,best_normalized_margin,normalized_b")
