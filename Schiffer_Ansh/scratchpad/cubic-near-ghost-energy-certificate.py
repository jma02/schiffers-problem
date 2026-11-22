"""Continuum energy-current test on Cartesian squares of the near cubic annulus.

Use --rows FIRST LAST (inclusive) for independent horizontal checkpoints.
"""
import argparse
import hashlib
import importlib.util
import math
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
here=Path(__file__).resolve().parent
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m
audit=next(p for p in (here,here.parent/"audit") if (p/"cubic-radial-tangent-certificate.py").exists())
model=load("tangent",audit/"cubic-radial-tangent-certificate.py")
v=model.v;arb=v.arb
N=model.N;K=16;b=0.1;Hnorm=math.sqrt(.25+b*b)
shape=np.array([b,-b,b])   # H signs are handled explicitly below.

def short_product(a,b):
    parts=[a[:,j:j+32]@b[j:j+32] for j in range(0,a.shape[1],32)]
    while len(parts)>1:
        parts=[parts[j]+parts[j+1] if j+1<len(parts) else parts[j] for j in range(0,len(parts),2)]
    return parts[0]

def setup(args):
    tr=v.Trial()
    p=next(q for q in (v.SCRATCH/"cubic-incidence-mfs448.npz",here.parent/"radiation"/"cubic-incidence-mfs448.npz") if q.is_file())
    assert hashlib.sha256(p.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
    data=np.load(p);co=data["coefficients"];modes=data["modes"]
    assert np.array_equal(data["sources"],tr.src)
    roots,mat=model.lobatto()
    xx=model.grid(arb("-2.7"),arb("2.7"),args.squares,roots)
    aa=model.grid(arb(0),2*v.pi,args.angles,roots)
    ang=np.array([float(x) for g in aa for x in g])
    rot=v.unit_exp(ang)
    phase=np.array([[v.midpoint((-v.ii*int(l)*x).exp(),arb("1.3e-16")) for l in modes] for row in aa for x in row]).T.copy()
    aq=np.array([[v.midpoint(arb(z),arb("2e-15")).real for z in row] for row in xx])
    # Taking the outgoing source sum at every angle node just once avoids
    # recombination of large arrays for each Cartesian interpolation square.
    c=short_product(co,phase)
    # A conservative Lobatto Lebesgue bound for degree twelve.
    L=2.60
    # Prove the bound by direct cardinal interval estimates on the whole
    # interval, using the DCT representation and a derivative reserve.
    t=np.linspace(-np.pi,np.pi,131073)
    ck=np.cos(t[:,None]*np.arange(N))
    assert np.max(np.sum(abs(ck@mat),axis=1))+np.pi/131072*12**2*3 <L
    angles_e,spatial_e=derivatives(co,args,L)
    # Wall radial graph lookup with explicitly bounded nearest-node error.
    nodes=v.angular_nodes(32768);zw=[v.wall(u) for u in nodes]
    z=np.array([v.midpoint(u,arb("2e-15")) for u in zw])
    jj=np.argsort(np.angle(z))
    ta=np.angle(z[jj]);wr=abs(z[jj])
    wall=(np.r_[ta[-1]-2*np.pi,ta,ta[0]+2*np.pi],np.r_[wr[-1],wr,wr[0]],z)
    return tr,c,rot,aq,mat,L,angles_e,spatial_e,wall

def derivatives(co,args,L):
    p=N;R=arb("2.75") if args.rmax<=2.25 else arb("2.80")
    # Plane angle derivatives of I and the directed frame (ikI,0).
    bell=[arb(1)]
    for j in range(p):bell.append(16*R*sum(math.comb(j,s)*bell[j-s] for s in range(j+1)))
    moment=sum(sum(abs(v.from_dyadic(z)) for z in row)*(abs(int(l))+1)**p for row,l in zip(co.T,range(-112,113)))
    width=2*v.pi/args.angles
    div=2**(model.DEG-1)*math.factorial(p)
    angular=(4*bell[p]+4*moment)*((width/2)**p)/div
    # Tabulate safe caps by source clearance. H_n(x) decreases in modulus.
    out=[]
    for step in range(5,111):
        dist=arb(step)/100
        H=v.hankel_sequence(16*dist,p+1)
        def deriv(q):
            return arb(8)**q*sum(math.comb(q,j)*abs(H[abs(q-2*j)]) for j in range(q+1))/4
        sd=max(4*(arb(16)**p+11417*deriv(p)),
               (arb(16)**(p+1)+11417*deriv(p+1))/4,
               (arb(16)**(p+1)+11417*deriv(p+1))/4)
        out.append(float((sd*(arb("2.7")/args.squares)**p/div).upper())+1e-14)
    return float(angular.upper())+1e-14,np.array(out)

def raw(points,tr,c,rot):
    off=points[:,None]-tr.src
    delta=np.sqrt(off.real**2+off.imag**2)
    x=16*delta;idx=np.rint(16*x).astype(int);dt=x-idx/16;ix=idx-tr.first
    # Some macro-square nodes may be in the padded interior. Handle 1<=x<2
    # by the same recurrence at additional certified centers.
    assert ix.min()>=0 and ix.max()<len(tr.table),(x.min(),x.max())
    h=tr.table[ix,-1];dh=np.zeros_like(h)
    for j in range(tr.table.shape[1]-2,-1,-1):
        dh=dh*dt+h;h=h*dt+tr.table[ix,j]
    P=short_product(h,c);gx=short_product(16*dh*off.real/delta,c);gy=short_product(16*dh*off.imag/delta,c)
    inc=v.unit_exp(16*(points.real[:,None]*rot.real+points.imag[:,None]*rot.imag))
    f=4*(inc-P)
    # Source projection first; the incident exact gradient is parallel to d.
    fd=4j*inc-(gx*rot.real+gy*rot.imag)/4
    fp=(gx*rot.imag-gy*rot.real)/4
    return np.stack((f,fd,fp),axis=-1)

def expand_low(c,e):
    # c is (box,x,y,angle,component), with V=(4U,Dr_d U/4,Dr_perp U/4).
    C=c.reshape(len(c),-1,3);base=C[:,0]
    hb=np.stack((-b*base[:,0]-.5j*base[:,1],.5j*base[:,0]+b*base[:,1],b*base[:,2]),axis=1)
    q0=np.real(np.sum(np.conj(base)*hb,axis=1))
    rest=C[:,1:]
    lin=2*np.sum(abs(np.real(np.einsum("bi,bji->bj",np.conj(hb),rest))),axis=1)
    # The only negative direction of H lies in the (U,Dr_d U) plane.
    # Multiplying H by (1, -2i(Hnorm-b)) gives -Hnorm times that vector.
    ev=-2j*(Hnorm-b)
    neg=np.sum(abs(rest[:,:,0]+np.conj(ev)*rest[:,:,1]),axis=1)/math.sqrt(1+abs(ev)**2)
    scale=np.linalg.norm(base,axis=1)+np.sum(np.linalg.norm(rest,axis=2),axis=1)
    return q0-lin-Hnorm*neg**2-Hnorm*e*(2*scale+e),scale

def transform(c,mat,axis):
    return model.transform(c,mat,axis)

def local_test(row,i,settings,args,consts):
    tr,c,rot,aq,mat,L,angular,spat,wall=settings
    step=5.4/args.squares;half=step/2;rho=half*math.sqrt(2)+1e-12
    center=complex(np.mean(aq[i]),np.mean(aq[row]))
    rr=abs(center)
    if rr<1.4 or rr-rho>args.rmax or rr+rho<args.rmin:return None
    rw=np.interp(np.angle(center),*wall[:2])
    # Radial function is 3.5-Lipschitz in angle; the wall parameter nodes
    # change physical angle by at most 1.85*2*pi/32768. The radial gap on
    # r>=1.35 is at most 3.7-Lipschitz in Euclidean coordinates.
    gap=rr-rw
    if gap+3.7*rho+.0014<.008:return None
    d0=min(abs(wall[2]-center))
    if gap<-.0014 and d0>rho+.00028:return None
    minsource=min(abs(center-tr.src))-rho-1e-12
    if minsource<.05:return "padded",center,minsource
    ist=max(5,min(110,math.floor(minsource*100)))-5
    errors=sorted((angular,spat[ist],spat[ist]),reverse=True)
    interp=errors[0]+L*errors[1]+L**2*errors[2]
    G=3.197e-6
    physical=math.sqrt((4*(3.309e-11+G*min(d0+rho+1e-12,max(0,gap+3.7*rho+.0014))))**2+(G/4)**2)
    # Per-component evaluation and every restriction error are covered here.
    error=physical+math.sqrt(3)*(interp+L**3*1.6e-8)+3e-7
    # Discard rear-only illumination blocks by the support plane bound.
    ac=np.angle(rot.reshape(args.angles,N)[:,N//2])
    use=np.where(np.real(center*np.exp(-1j*ac))+rho+(rr+rho)*np.pi/args.angles>=-1e-10)[0]
    if args.angle_subset:use=use[np.isin(use,args.angle_subset)]
    if len(use)==0:return None
    aa=(use[:,None]*N+np.arange(N)).ravel()
    points=(aq[i,:,None]+1j*aq[row,None,:]).ravel()
    v0=raw(points,tr,c[:,aa],rot[aa]).reshape(N,N,len(use),N,3)
    assert np.max(abs(v0))<120
    out=transform(transform(transform(v0,mat,0),mat,1),mat,3).transpose(2,0,1,3,4)
    if args.scalar:
        return scalar_boxes(out,error,center,half,use,args,wall)
    low,scale=expand_low(out,error)
    unresolved=np.flatnonzero(low<=1e-12)
    count=len(use);depth=0;weak=np.inf;fail=[]
    lob=consts
    def split(a,lev,box):
        nonlocal count,depth,weak
        ans,sc=expand_low(a[None],error)
        if ans[0]>1e-12:
            weak=min(weak,ans[0]);depth=max(depth,lev);return True
        xs,ys,as_=box
        middle=complex((xs[0]+xs[1])/2,(ys[0]+ys[1])/2)
        rbox=math.hypot(xs[1]-xs[0],ys[1]-ys[0])/2
        r=abs(middle)
        if r-rbox>args.rmax or r+rbox<args.rmin:return True
        rw=np.interp(np.angle(middle),*wall[:2])
        if r-rw+3.7*rbox+.0014<.008:return True
        ang=(as_[0]+as_[1])/2
        if (middle.real*math.cos(ang)+middle.imag*math.sin(ang)
                +rbox+(r+rbox)*(as_[1]-as_[0])/2)<-1e-10:return True
        if lev>=args.depth:
            fail.append((box,ans[0],sc[0],error));return False
        dims=[np.sum(abs(np.take(a,np.arange(1,N),axis=d))) for d in range(3)]
        axis=int(np.argmax(dims))
        cut=(box[axis][0]+box[axis][1])/2
        # Nodes in local array are ascending physical coordinate, hence the
        # DCT parameter +1 is the physical low endpoint.
        for k in range(2):
            sub=list(box)
            sub[axis]=(box[axis][0],cut) if k==0 else (cut,box[axis][1])
            count+=1
            if not split(transform(a,lob[1-k],axis),lev+1,sub):return False
        return True
    # A small error in the coefficient computations is paid by an additive
    # error to the field, above; all decisions treat unresolved boxes as fails.
    for j in unresolved:
        aindex=use[j]
        box=[(min(aq[i]),max(aq[i])),(min(aq[row]),max(aq[row])),
             (2*np.pi*aindex/args.angles,2*np.pi*(aindex+1)/args.angles)]
        if not split(out[j],0,box) and len(fail)>=2:break
    if np.any(low>1e-12):weak=min(weak,min(low[low>1e-12]))
    return count,depth,weak,fail,error

SCALAR={}
def scalar_tools(n):
    if n in SCALAR:return SCALAR[n]
    m=2*n-1
    a=np.array([[v.midpoint((v.pi*i*j/(m-1)).cos(),arb("1.3e-16")).real for j in range(m)] for i in range(m)])
    weights=np.ones(m);weights[[0,-1]]=.5
    d=a*weights[None,:]*weights[:,None]*2/(m-1)
    cuts=[]
    for side in (1,-1):
        z=np.zeros((m,m));z[0,0]=1;z[0,1]=side/2;z[1,1]=.5
        for j in range(1,m-1):
            p=z[:,j];w=np.zeros(m);w[1]=p[0];w[:-1]+=p[1:]/2;w[2:]+=p[1:-1]/2
            z[:,j+1]=w+side*p-z[:,j-1]
        cuts.append(z)
    SCALAR[n]=(a[:,:n],d,cuts)
    return SCALAR[n]

def mode_axis(c,a,i):
    z=np.moveaxis(c,i,0)
    return np.moveaxis((a@z.reshape(z.shape[0],-1)).reshape((len(a),*z.shape[1:])),0,i)

def scalar_boxes(vv,error,center,half,use,args,wall):
    deg=args.poly; a,d,cuts=scalar_tools(deg);count=len(use);depth=0;weak=np.inf;fails=[]
    small=vv[:,:deg,:deg,:deg].copy(); vv[:,:deg,:deg,:deg]=0
    omitted=np.sum(abs(vv),axis=(1,2,3,4))+3e-10
    for ax in range(1,4):small=mode_axis(small,a,ax)
    f,g,h=small[...,0],small[...,1],small[...,2]
    p=abs(f)**2;q=abs(g)**2+abs(h)**2
    sval=np.stack((np.imag(f.conj()*g)+b*(q-p),q+p),axis=-1)
    for ax in range(1,4):sval=mode_axis(sval,d,ax)
    # Numerical construction and all dyadic scalar restrictions are paid
    # relative to this box's own trial amplitudes, including at tiny fields.
    amplitude=np.max(np.sum(abs(small),axis=-1),axis=(1,2,3))
    round_budget=1e-8*amplitude**2+2e-16
    def rec(a,eps,zround,box,level):
        nonlocal count,depth,weak
        simple=a[:2,:2,:2,0]
        corn=simple
        for k in range(3):corn=mode_axis(corn,np.array([[1.,1.],[1.,-1.]]),k)
        mass=np.sum(abs(a[...,0]));power=np.sum(abs(a[...,1]))+zround
        target=zround+Hnorm*eps*(2*math.sqrt(power)+eps)
        low=float(corn.min()-(mass-np.sum(abs(simple)))-2e-10*(mass+1e-12)-target)
        if low>0:
            weak=min(weak,low);depth=max(depth,level);return True
        cx,cy,ca,hx,hy,ha=box; r=math.hypot(cx,cy); pad=math.hypot(hx,hy)+2e-13
        if r-pad>args.rmax or r+pad<args.rmin:return True
        rw=np.interp(math.atan2(cy,cx),*wall[:2])
        if r-rw+3.7*pad+.0014<.008:return True
        if cx*math.cos(ca)+cy*math.sin(ca)+pad+(r+pad)*ha < -1e-10:return True
        if level>=args.depth:
            fails.append((box,low,target));return False
        axis=int(np.argmax([np.sum(abs(np.take(a[...,0],range(1,len(a)),axis=j))) for j in range(3)]))
        for k,m in enumerate(cuts):
            dest=list(box);dest[3+axis]/=2;dest[axis]+=(2*k-1)*dest[3+axis];count+=1
            if not rec(mode_axis(a,m,axis),eps,zround,dest,level+1):return False
        return True
    for j in range(len(use)):
        box=(center.real,center.imag,2*np.pi*(use[j]+.5)/args.angles,half,half,np.pi/args.angles)
        if not rec(sval[j],error+omitted[j],round_budget[j],box,0) and len(fails)>=2:break
    return count,depth,weak,fails,error

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--rows",nargs=2,type=int)
    ap.add_argument("--cols",nargs=2,type=int)
    ap.add_argument("--squares",type=int,default=108)
    ap.add_argument("--angles",type=int,default=128)
    ap.add_argument("--depth",type=int,default=24)
    ap.add_argument("--rmax",type=float,default=2.25)
    ap.add_argument("--rmin",type=float,default=0.)
    ap.add_argument("--scalar",action="store_true")
    ap.add_argument("--poly",type=int,default=6)
    ap.add_argument("--angle-subset",nargs="*",type=int)
    args=ap.parse_args()
    assert args.rmax+math.sqrt(2)*5.4/args.squares<=(2.75 if args.rmax<=2.25 else 2.80)
    assert args.depth<=24 and 2<=args.poly<=6
    settings=setup(args)
    # Add centers down to k*r=.5 for harmless padding inside the native
    # obstacle; the public kernel table otherwise starts at 2.
    tr=settings[0];first=12;extra=[]
    for j in range(first,tr.first):
        x=arb(j)/16
        q=[v.acb(-x.bessel_y(0),x.bessel_j(0))/4,v.acb(x.bessel_y(1),-x.bessel_j(1))/4]
        for t in range(15):
            q.append(-((t+1)**2*q[t+1]+x*q[t]+(q[t-1] if t else 0))/(x*(t+1)*(t+2)))
        extra.append([v.midpoint(s,arb("5e-16")) for s in q])
    tr.table=np.vstack((extra,np.pad(tr.table,((0,0),(0,6)))));tr.first=first
    lo,hi=args.rows or (0,args.squares-1)
    le,ri=args.cols or (0,args.squares-1)
    restrictions=[model.restriction(-1),model.restriction(1)]
    allbad=[];total=0
    for row in range(lo,hi+1):
        leaves=0;dep=0;w=np.inf;bad=[]
        for i in range(le,ri+1):
            result=local_test(row,i,settings,args,restrictions)
            if result is None:continue
            if result[0]=="padded":bad.append((i,"pad"));continue
            num,level,weak,fail,error=result
            leaves+=num;dep=max(dep,level);w=min(w,weak)
            if fail:bad.append((i,fail[0]))
        print("row",row,"leaves",leaves,"depth",dep,"min",w,"fails",len(bad),bad[:1],flush=True)
        allbad.extend((row,f) for f in bad);total+=leaves
    print("total",total,"failed squares",len(allbad),flush=True)
    if allbad:raise SystemExit(1)
if __name__=="__main__":main()
