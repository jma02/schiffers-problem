"""Validate a three-path, all-azimuth cubic continuation from a frozen mode fit.

Arguments: python-flint-directory, input-MFS.npz, trial-polynomials.npz,
stage (axes or integrals), path index (0,1,2).
"""
from pathlib import Path
import hashlib
import sys
sys.path.insert(0,sys.argv[1])
import numpy as np
from flint import arb as q, acb, acb_mat, ctx

ctx.prec=220
I=acb(0,1)
PI=q.pi()
aa,bb,cc=[q(s)*(I*q(a)).exp() for s,a in [(".32",".22"),(".16",".85"),(".045","-.41")]]
root=acb(q(".67425549"),q(".07812340"))
def poly(z): return 2*z**4-aa*z*z-2*bb*z-3*cc
def dpoly(z): return 8*z**3-2*aa*z-2*bb
for _ in range(5):
    root=(root-poly(root)/dpoly(root)).mid()
rad=q("1e-54")
assert abs(poly(root))+rad**2*(abs(12*root**2-aa)+rad*abs(8*root)+2*rad**2)<rad*abs(dpoly(root))
root+=acb(q(0,rad),q(0,rad))
T=-abs(root).log()
dir0=root/abs(root)
ctx.prec=180
sourcefile=Path(sys.argv[2])
model=np.load(sourcefile)
trial=np.load(sys.argv[3])
assert trial['source_sha256'].item()==hashlib.sha256(sourcefile.read_bytes()).hexdigest()
assert trial['source_sha256'].item()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
modes=model['modes']
assert np.array_equal(modes,trial['modes'])
L=int(modes[-1])
assert np.array_equal(modes,np.arange(-L,L+1))
path=int(sys.argv[5])
delta=[q(0),q(".18"),-q(".18")][path]
rows=trial['coefficients'][path]
deg=len(rows[0])-1
def dy(z):
    return acb(float(z.real),float(z.imag))
def matdy(a):
    return acb_mat([[dy(v) for v in row] for row in a])
def co(v,sgn):
    w=dir0*(sgn*T*v+I*delta*(1-v)).exp()
    terms=[aa/w,bb/w**2,cc/w**3]
    return 2*w+sum(terms),(T-sgn*I*delta)*(2*w-sum(j*t for j,t in enumerate(terms,1)))
z0=co(q(0),1)[0]
def norm_rows(x):
    return max(sum(abs(x[i,j]) for j in range(x.ncols())).upper() for i in range(x.nrows()))
def basis(v,derivative=False):
    # The value at v=0 is removed from each basis polynomial.
    y=2*v-1
    ts=[q(1),y]; ds=[q(0),q(2)]
    for n in range(2,deg+1):
        ds.append(4*ts[-1]+2*y*ds[-1]-ds[-2])
        ts.append(2*y*ts[-1]-ts[-2])
    return ds if derivative else [val-(-1)**i for i,val in enumerate(ts)]
def bn(v): return acb_mat([basis(x) for x in v])
def interp(n,rho,bound,nodal):
    return (1+2*q(n+1).log()/PI)*nodal+4*bound*rho**(-n)/(rho-1)
def points(n):
    return [(1+(PI*j/n).cos())/2 for j in range(n+1)]
def modal_inc(z,zbar,largest):
    arg=-64*z*zbar
    plus=minus=acb(1)
    out=[None]*(2*largest+1)
    out[largest]=arg.hypgeom_0f1(1)
    for j in range(1,largest+1):
        plus*=8*I*z/j
        minus*=8*I*zbar/j
        factor=arg.hypgeom_0f1(j+1)
        out[largest+j]=plus*factor
        out[largest-j]=minus*factor
    return out


def axes():
    sources=list(map(dy,model['sources']))
    coeff=matdy(model['coefficients'])
    assert sum(abs(dy(v)) for v in model['coefficients'].flat)<q("3e4")
    bound=q("1e17"); rho=q("1.15"); n=476
    # Checks on the full ellipse. The maximum or real-part minimum of each
    # analytic coordinate is attained at its boundary.
    for j in range(256):
        ang=q((2*j+1)*PI/256,(PI/256).upper())
        e=(rho*(I*ang).exp()+1/(rho*(I*ang).exp())+2)/4
        z,d=co(e,1)
        assert z.real>q("2.27") and abs(z)<q("3.6") and abs(z-z0)<q("1.25") and abs(d)<3
    assert max(z.real.upper() for z in sources)<q("2.224") and max(abs(z).upper() for z in sources)<q("2.28")
    assert abs(z0)<q("2.53") and z0.real>q("2.27")
    # Re w >16*.046²/6>.005, |Im w|<=8*1.25=10. W'<=128*3*6/(16*.046).
    hank1=q(10).exp()*(2/(PI*q(".005"))).sqrt()*101
    assert q("3e4")/4*hank1*128*3*6/(16*q(".046"))<bound/3
    # On |Im α|≤.1, use z=conj(zbar) plus the displacement z−z0.
    # Both axis-derivative incident Fourier l1 sums are bounded by contour shift.
    inc=8*3*q(".1").exp()*(8*(q("1.25")*q(".1").exp()+2*q("2.53")*q(".1").sinh())).exp()
    assert 2*inc/(1-(-q(".1")).exp())<bound/3
    for row in rows[:2]:
        assert sum(2*abs(dy(c))*j**2*rho**j for j,r in enumerate(row) for c in r)<bound/3
    # Positive real path bounds give rapidly decaying unresolved angular
    # plane harmonics even after shifting the index by one derivative.
    fac=q(1)
    for j in range(1,L+1): fac*=q("28.8")/j
    inc_tail=2*24*fac*(q(64)*q("3.6")*q("2.53")/(L+1)).exp()/(1-q("28.8")/(L+1))
    # Bind the rigorous Bessel product and the same finite Chebyshev basis
    # in strips of moderate row count to keep memory small.
    dp=[matdy(rows[j]) for j in (0,1)]
    grid=points(n)
    worst=q(0)
    for start in range(0,len(grid),12):
        native=[[],[]]; incident=[[],[]]
        vv=grid[start:start+12]
        for v in vv:
            z,d=co(v,1)
            layer=[[],[]]
            for y in sources:
                w=16*((z-y)*(z0-y).conjugate()).sqrt()
                j1,y1=w.bessel_j(1),w.bessel_y(1)
                c=32*I*d*(z0-y).conjugate()/w
                layer[0].append(c*(j1+I*y1))
                layer[1].append(-c.conjugate()*(j1.conjugate()+I*y1.conjugate()))
            native[0].append(layer[0]);native[1].append(layer[1])
            inc0=modal_inc(z,z0.conjugate(),L+1)
            inc1=modal_inc(z0,z.conjugate(),L+1)
            incident[0].append([8*I*d*inc0[l+L] for l in range(-L,L+1)])
            incident[1].append([8*I*d.conjugate()*inc1[l+L+2] for l in range(-L,L+1)])
        dcheb=acb_mat([basis(v,True) for v in vv])
        for j in (0,1):
            vals=acb_mat(incident[j])+acb_mat(native[j])*coeff-dcheb*dp[j]
            worst=max(worst,norm_rows(vals))
    uniform=interp(n,rho,bound,worst)+inc_tail
    print("path",path,"native axis derivatives nodes / all directions uniform",worst,uniform,flush=True)
    assert uniform<q("1.1e-7")


def integrals():
    # Ellipse rho=2 in t with real v or in v with real t, hence u and v-u
    # lie within radius 1.125. The deformed orientation gives |t_base|^±1
    # ≤exp(.388*1.125+.18*.375)<1.66.
    fac=(q(".388")*q("1.125")+q(".18")*q(".375")).exp()
    assert fac<q("1.66")
    speed=(q(".388")+q(".18"))*(2*fac+q(".32")*fac+q(".32")*fac**2+q(".135")*fac**3)
    assert speed<q("3.1")
    assert 64*(speed*q("1.125"))**2<800
    rows_norm=max(sum(2*abs(dy(c))*2**i for i,row in enumerate(mat) for c in row) for mat in rows)
    bound=q("1e43")
    assert 6*64*speed**2*q("1.125")**2*(2*q(800).sqrt()).exp()*rows_norm<bound
    nq=120
    quad=[((1+x)/2,w/2) for x,w in [q.legendre_p_root(nq,j,weight=True) for j in range(nq)]]
    n=248
    grid=points(n)
    mats=[matdy(row) for row in rows]
    errs=[q(0)]*3
    for start in range(0,len(grid),9):
        kk=[[],[],[],[],[],[]]
        vv=grid[start:start+9]
        for v in vv:
            zp=co(v,1)[0]-z0
            zm=z0-co(v,-1)[0]
            op=[[],[],[]];vals=[]
            for t,w in quad:
                u=v*t
                xp,dp=co(u,1)
                xm,dm=co(u,-1)
                xp-=z0;xm=z0-xm
                ca=64*v*w*dp*zm.conjugate()*(64*(zp-xp)*zm.conjugate()).hypgeom_0f1(2)
                cb=64*v*w*dm.conjugate()*zp*(64*(zm-xm).conjugate()*zp).hypgeom_0f1(2)
                cf=-64*v*w*dm*zm.conjugate()*(-64*(zm-xm)*zm.conjugate()).hypgeom_0f1(2)
                op[0].append(ca);op[1].append(cb);op[2].append(cf);vals.append(basis(u))
            out=acb_mat(op)*acb_mat(vals)
            for j in range(3):
                row=[out[j,k] for k in range(deg+1)]
                kk[2*j].append(row)
                kk[2*j+1].append([a.conjugate() for a in row])
        a,ac,b,bc,f,fc=map(acb_mat,kk)
        zero=bn(vv)
        results=[(zero+a)*mats[0]+(zero+b)*mats[2],(zero+ac)*mats[1]+(zero+bc)*mats[3],
                 (zero+f)*mats[3]+(zero+fc)*mats[2]-zero*mats[4]]
        errs=[max(old,norm_rows(cur)) for old,cur in zip(errs,results)]
    nodal=max(errs)+4*bound/q(2)**(2*nq-1)
    sup=interp(n,q(2),bound,nodal)
    deriv=2*n*n*(1+2*q(n+1).log()/PI)*nodal+16*bound*(n+1)**2/q(2)**n
    print("path",path,"three all-angle integral residual nodes",errs,"v sup and derivative",sup,deriv,flush=True)
    assert sup<q("6e-10") and deriv<q(".00007")


if __name__=="__main__":
    {"axes":axes,"integrals":integrals}[sys.argv[4]]()
