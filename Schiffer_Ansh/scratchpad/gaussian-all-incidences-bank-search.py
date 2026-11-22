"""Find a small receiver bank for the fixed eccentric pair and any one incidence."""
from pathlib import Path
import importlib.util
import sys
import os

os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np

fn=Path(__file__).with_name("gaussian-beam-nested-ovals.py")
spec=importlib.util.spec_from_file_location("beam",fn)
m=importlib.util.module_from_spec(spec)
sys.modules["beam"]=m
spec.loader.exec_module(m)


def plane_columns(shape, n, omega, directions):
    z=shape.frame(m.directions(2*n))[0]
    src=shape.center+.9*(shape.frame(m.directions(n))[0]-shape.center)
    x=16*abs(z[:,None]-src)
    mat=.25*(1j*m.bessel_real("j0",x)-m.bessel_real("y0",x))
    c=np.linalg.lstsq(mat,np.exp(16j*m.dot(z[:,None],directions)),rcond=2e-14)[0]
    return np.exp(-16j*m.dot(omega[:,None],src))@c


def main():
    D,K=m.geometry(16)
    omega=np.exp(1j*m.directions(96))
    directions=np.exp(1j*m.directions(360))
    F=plane_columns(D,240,omega,directions)
    focus=D.frame(m.directions(96))[0]
    on_inner=K.frame(m.directions(512))[0]
    inner_kernel=np.exp(-16j*m.dot(omega[:,None],on_inner))
    bound=2*(2*np.pi*.84/.49)*np.sqrt(.25+4*16**2*.80**2)
    vals=[]
    for b in range(24):
        angle=2*np.pi*b/24
        _,weights=m.beam_data(0j,angle,36,96)
        beam=np.exp(16j*m.dot(focus[:,None],omega))*weights[None,:]
        outer=abs(beam@F)
        ceiling=np.max(abs(beam@inner_kernel),axis=1)*bound
        for j in range(len(focus)):
            vals.append((b,j,outer[j]-ceiling[j],ceiling[j],outer[j]))
    margins=np.array([q[2] for q in vals])
    chosen=[]
    left=np.full(len(directions),-1e9)
    best=int(np.argmax(np.min(margins,axis=1)))
    print("best individual ceiling gap",min(margins[best]),vals[best][0],vals[best][1],vals[best][3])
    # For each size seek a high uniform lower envelope.
    for degree in range(1,6):
        merit=np.mean(np.maximum(left[None,:],np.minimum(margins,12)),axis=1)
        ix=int(np.argmax(merit))
        chosen.append(ix)
        for _ in range(3):
            for h in range(len(chosen)):
                other=chosen[:h]+chosen[h+1:]
                base=np.max(margins[other],axis=0) if other else np.full(len(directions),-1e9)
                possible=np.maximum(base[None,:],margins)
                # Prefer smallest angle margin, then average over its lowest values.
                score=.8*np.min(possible,axis=1)+.2*np.mean(np.partition(possible,15,axis=1)[:,:15],axis=1)
                chosen[h]=int(np.argmax(score))
        left=np.max(margins[chosen],axis=0)
        print('size',degree,'worst',min(left),'choices',[(vals[i][0],vals[i][1],vals[i][3]) for i in chosen])
    print('all geometry candidates min max',np.min(np.max(margins,axis=0)))


if __name__=="__main__": main()
