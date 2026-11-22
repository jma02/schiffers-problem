"""Find and certify a complex pressure zero on the unmodified cubic true wall."""
from pathlib import Path
import hashlib
import runpy
import argparse
import numpy as np

scratch=next(p for p in Path(__file__).resolve().parents if (p/"cubic-vortex-ring-search.py").is_file())
v=runpy.run_path(str(scratch/"certify-cubic-exterior-network.py"))
ring=runpy.run_path(str(scratch/"cubic-vortex-ring-search.py"))
arb,acb,ii,pi=[v[n] for n in ("arb","acb","ii","pi")]
bank=next(p for p in (scratch/"cubic-incidence-mfs448.npz",
                      scratch/".worktrees/radiation/cubic-incidence-mfs448.npz") if p.is_file())
assert hashlib.sha256(bank.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
data=ring["bank"]()


def pilot():
    def geometry(t):
        w=np.exp(1j*np.asarray(t))
        a,b,c=.32*np.exp(.22j)/w,.16*np.exp(.85j)/w**2,.045*np.exp(-.41j)/w**3
        return 2*w+a+b+c,2*w-a-2*b-3*c
    def field(t,a):
        z,n=geometry(t)
        _,x,y,*_=ring["at"](z,a,data,False)
        n=np.atleast_1d(n)
        return 16*(x*n.real[:,None]+y*n.imag[:,None])
    n=384
    t=np.arange(n)*2*np.pi/n
    q=field(t,t)
    corners=[q,np.roll(q,-1,0),np.roll(np.roll(q,-1,0),-1,1),np.roll(q,-1,1)]
    wind=sum(np.angle(corners[(k+1)%4]*corners[k].conj()) for k in range(4))
    out=[]
    for i,j in zip(*np.where(abs(wind)>4)):
        t0,a0=2*np.pi*(i+.5)/n,2*np.pi*(j+.5)/n
        for _ in range(20):
            h=1e-5
            y=field(t0,a0).item()
            u=(field(t0+h,a0).item()-field(t0-h,a0).item())/(2*h)
            w=(field(t0,a0+h).item()-field(t0,a0-h).item())/(2*h)
            jac=np.array([[u.real,w.real],[u.imag,w.imag]])
            if abs(y)<1e-11:break
            step=np.linalg.solve(jac,[y.real,y.imag])
            t0-=np.clip(step[0],-.02,.02);a0-=np.clip(step[1],-.02,.02)
        if abs(y)<1e-9:
            out.append((np.linalg.svd(jac,compute_uv=False)[-1],
                        t0,a0,np.linalg.inv(jac).tolist()))
    print("pilot",sorted(out,reverse=True)[:3],flush=True)


def check():
    table=v["Trial"]()
    src,coeff,modes=data
    assert np.array_equal(src,table.src) and np.array_equal(modes,np.arange(-112,113))
    assert sum(abs(v["from_dyadic"](z)) for z in coeff.flat)<11417
    center=(arb(".03542972863"),arb(".00933840239"))
    width=arb(".001")
    n=512
    varying=[-width+2*width*j/n for j in range(n+1)]
    rows=[(-23.186792,17.952208),(-21.107207,13.801487)]
    a,b,c=v["a"]
    def points(ts):
        zz,nn=[],[]
        for t in ts:
            e=(ii*t).exp()
            z=v["wall"](e)
            normal=2*e-a/e-2*b/e**2-3*c/e**3
            zz.append(v["midpoint"](z,arb("2e-15")))
            nn.append(v["midpoint"](normal,arb("3e-15")))
        return np.array(zz),np.array(nn)
    def kernels(z,norm):
        diff=z[:,None]-src
        dist=abs(diff)
        arg=16*dist
        ind=np.rint(16*arg).astype(int)
        delta=arg-ind/16
        ind-=table.first
        assert ind.min()>=0 and ind.max()<len(table.table)
        p=table.table[ind,-1]
        dp=np.zeros_like(p)
        for j in range(table.table.shape[-1]-2,-1,-1):
            dp=dp*delta+p
            p=p*delta+table.table[ind,j]
        return dp*(16*(diff.conj()*norm[:,None]).real/dist)
    def angle_data(aa):
        nodes=np.array([v["midpoint"]((ii*t).exp(),arb("1.3e-16")) for t in aa])
        angles=np.array([[v["midpoint"]((-ii*int(m)*t).exp(),arb("1.3e-16"))
                          for t in aa] for m in modes])
        return nodes,angles
    remainder=float(arb("3e8")*(2*width/(n*arb(".02")))**4)
    for axis in range(2):
        for sig in (-1,1):
            t=([center[0]+sig*width] if axis==0 else [center[0]+h for h in varying])
            alpha=([center[1]+h for h in varying] if axis==0 else [center[1]+sig*width])
            z,norm=points(t)
            nodes,angles=angle_data(alpha)
            ker=kernels(z,norm)
            scattered=(ker@coeff)@angles if axis==0 else ker@(coeff@angles)
            inc=16j*(norm[:,None]*nodes.conj()).real*v["unit_exp"](16*(z[:,None]*nodes.conj()).real)
            q=(inc-scattered).ravel()
            row=np.array(rows[axis])
            projection=sig*(row[0]*q.real+row[1]*q.imag)
            dif2=np.max(abs(projection[:-2]+projection[2:]-2*projection[1:-1]))
            # Cubic-to-chord variation <= .30 maximum nodal second difference.
            err=np.linalg.norm(row)*(2.775*3.197e-6+remainder+2e-6)+1e-10
            margin=float(projection.min()-.30*dif2-err)
            print("face",axis,sig,"margin",margin,flush=True)
            assert margin>0


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--pilot",action="store_true")
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    if args.pilot:pilot()
    if args.check:check()
