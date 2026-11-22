"""Test two wall collars from the critical mark to its opposite physical ray."""
import importlib.util
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("count",here/"cubic-near-lit-hemisphere.py")
n=importlib.util.module_from_spec(spec);spec.loader.exec_module(n)
v=n.v;arb=v.arb

def main():
    tr,co,modes=n.make_trial()
    nt,na=4096,4096
    tw=np.array([v.midpoint(z,arb("1.3e-16")) for z in v.angular_nodes(na)])
    walls,units=v.network_input(v.angular_nodes(nt))
    z=np.array([v.midpoint(x,arb("2e-15")) for x in walls])
    u=np.array([v.midpoint(x,arb("1.3e-16")) for x in units])
    phi=np.angle(u);mark=.1311800181842441
    sep=(phi-mark)%(2*np.pi)
    # Include a slight overlap at the two endpoints.
    masks=((sep<np.pi+.004)|(sep>2*np.pi-.004),sep>np.pi-.004)
    masks=(masks[0],masks[1]|(sep<.004))
    best=np.full((2,na),np.inf)
    for j in range(0,nt,64):
        bb=slice(j,j+64);off=z[bb,None]-tr.src
        x=16*abs(off);idx=np.rint(16*x).astype(int);dt=x-idx/16;ix=idx-tr.first
        der=np.zeros_like(x,complex)
        for k in range(tr.table.shape[1]-1,0,-1):der=der*dt+k*tr.table[ix,k]
        kk=16*der*np.real(off*np.conj(u[bb,None]))/abs(off)
        ac=kk@co
        spectrum=np.zeros((len(ac),na),complex);spectrum[:,modes%na]=ac
        sc=v.radix_transform(spectrum,tw,-1)
        dot=np.real(u[bb,None]*np.conj(tw))
        inc=v.unit_exp(16*np.real(z[bb,None]*np.conj(tw)))*16j*dot
        q=inc-sc
        for k,mask in enumerate(masks):
            best[k]=np.minimum(best[k],np.min(abs(q),axis=0,where=mask[bb,None],initial=np.inf))
    angle=2*np.pi*np.arange(na)/na
    front=np.cos(angle-mark)>=-0.01
    overall=np.min(np.where(front,np.max(best,axis=0),np.inf))
    idx=np.argmin(np.where(front,np.max(best,axis=0),np.inf))
    print("front paired arcs minimum",overall,"at",angle[idx],"two minima",best[:,idx],flush=True)
    for i in np.argsort(np.where(front,np.max(best,axis=0),np.inf))[:10]:
        print(i,angle[i],best[:,i],flush=True)
if __name__=="__main__":main()
