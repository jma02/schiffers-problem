"""Locate native zero candidates for the 6.7 trilobe, without inferring absence from samples."""
import json
from pathlib import Path
import numpy as np
from trilobe_rayleigh_trial import hankel

k=6.7
source=json.loads(Path(__file__).with_name('trilobe-incidence-67-coeffs.json').read_text())
N,M=source['radial_degree'],source['incident_degree']
n=np.arange(N+1);m=np.arange(M+1)
weights=[np.vectorize(float.fromhex)(source[f+'_re'])+1j*np.vectorize(float.fromhex)(source[f+'_im']) for f in ['cos','sin']]
base=hankel(np.array([k]),N)[0]
scale=.88**n/base


def sweep(nt=480,nh=145,nd=80):
    angles=np.arange(nt+1)*2*np.pi/nt
    dirs=np.linspace(0,np.pi/3,nd+1)
    lifts=np.arange(nh+1)*.025
    C=np.cos(m[:,None]*dirs);S=np.sin(m[:,None]*dirs)
    prev=None;ndetect=0; margin=[(float("inf"),None) for i in range(4)]
    for j,th in enumerate(angles):
        r0=1+.12*np.cos(3*th);rr=r0+lifts
        coeff=np.cos(n*th)[:,None]*(weights[0]@C)+np.sin(n*th)[:,None]*(weights[1]@S)
        H=hankel(k*rr,N+1);T=(H[:,:-1]*scale)@coeff+np.exp(1j*k*rr[:,None]*np.cos(th-dirs))
        U=T.copy();U[1:]=(T[1:]-T[0])/lifts[1:,None]
        U[0]=((n/r0*H[0,:-1]-k*H[0,1:])*scale)@coeff+1j*k*np.cos(th-dirs)*np.exp(1j*k*r0*np.cos(th-dirs))
        for l,(z,lo,hi) in enumerate([(U,0,1),(U,1,19),(T,18,61),(T,60,nh+1)]):
            v=np.abs(z[lo:hi]);u,d=np.unravel_index(np.argmin(v),v.shape)
            if v[u,d]<margin[l][0]: margin[l]=(float(v[u,d]),[float(th),float(lifts[u+lo]),float(dirs[d])])
        if prev is not None:
            vertices=np.stack([prev[:-1],prev[1:],U[1:],U[:-1]])
            wind=np.rint(np.sum(np.angle(np.roll(vertices,-1,axis=0)/vertices),axis=0)/(2*np.pi)).astype(int)
            hit=np.argwhere(wind!=0)
            if len(hit):
                ndetect+=len(hit)
                if ndetect <700:
                    for h,d in hit[::max(1,len(hit)//3)]:
                        print('charged sample cell',j,h,d,'theta,height,delta',th,lifts[h],dirs[d],'winding',wind[h,d],flush=True)
        prev=U
    print('total charged samples',ndetect,flush=True)
    print('minima wall derivative, near divided, mid full, far full',margin,flush=True)


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("--zoom",action="store_true")
    ap.add_argument("--newton",action="store_true")
    ap.add_argument("--minimum",action="store_true")
    args=ap.parse_args()
    if args.minimum:
        def amp(v):
            a,h,d=v;r=1.+.12*np.cos(3*a)+h
            al=hankel(np.array([k*r]),N)[0]*scale
            return abs(np.exp(1j*k*r*np.cos(a-d))+(al*np.cos(n*a))@weights[0]@np.cos(m*d)+(al*np.sin(n*a))@weights[1]@np.sin(m*d))
        for a0,d0 in [(1.02,4.26),(.97,4.36),(1.045,4.20),(.94,4.47)]:
            x0=np.array([a0,.48,d0]);simplex=[x0]+[x0+e*.006 for e in np.eye(3)]
            for _ in range(180):
                simplex.sort(key=amp);center=sum(simplex[:-1])/3; worst=simplex[-1];test=center+(center-worst)
                if amp(test)<amp(simplex[0]):
                    other=center+2*(test-center);simplex[-1]=min([test,other],key=amp)
                elif amp(test)<amp(simplex[-2]):simplex[-1]=test
                else:
                    other=center+(.5 if amp(test)>amp(worst) else -.5)*(worst-center)
                    if amp(other)<min(amp(test),amp(worst)):simplex[-1]=other
                    else:simplex=[simplex[0]+.5*(v-simplex[0]) for v in simplex]
            print('continuous minimum estimate',simplex[0],amp(simplex[0]),flush=True)
    elif args.newton:
        for j in range(330,382,2):
            a=np.pi*j/1152;rho=1+.12*np.cos(3*a)
            def value(h,d):
                al=hankel(np.array([k*(rho+h)]),N)[0]*scale
                return np.exp(1j*k*(rho+h)*np.cos(a-d))+(al*np.cos(n*a))@weights[0]@np.cos(m*d)+(al*np.sin(n*a))@weights[1]@np.sin(m*d)
            x=np.array([.4875,4.36])
            for _ in range(18):
                v=value(*x);ve=np.array([v.real,v.imag])
                if abs(v)<1e-11:break
                gr=np.array([(value(*(x+e*1e-6))-value(*(x-e*1e-6)))/2e-6 for e in np.eye(2)])
                J=np.array([gr.real,gr.imag]);dx=np.linalg.solve(J,-ve)
                x+=dx/max(1,20*np.linalg.norm(dx))
            print(j,x,abs(value(*x)),flush=True)
    elif not args.zoom:
        sweep()
    else:
        h=np.linspace(0,1.5,121)
        z=np.linspace(0,2*np.pi,3001);Q=np.cos(m[:,None]*z);S=np.sin(m[:,None]*z)
        for j in range(304,385,2):
            a=np.pi*j/1152;rho=1+.12*np.cos(3*a); rr=rho+h; H=hankel(k*rr,N+1)
            c=np.cos(a-z);T=np.exp(1j*k*rr[:,None]*c)+((H[:,:-1]*scale)*np.cos(n*a))@weights[0]@Q+((H[:,:-1]*scale)*np.sin(n*a))@weights[1]@S
            T[1:]=(T[1:]-T[0])/h[1:,None];T[0,:]=100
            amp=np.abs(T); i,d=np.unravel_index(amp.argmin(),amp.shape)
            print(j,round(amp[i,d],6),'theta,height,delta',a,h[i],z[d],flush=True)
