"""First k derivative of the five-polynomial scalar consistency test."""
from cubic_incidence_transfer_certificate import (
    q,acb,acb_mat,PI,I,T,co,z0,rows,deg,dy,matdy,norm_rows,basis,bn,points,interp)
from pathlib import Path
import numpy as np
import os


def run():
    # e=2 Bernstein maximum gives coordinate speeds <=3.1, arguments <800.
    # Real powers obey these as analytic reflected functions on the same ellipse.
    sums=max(sum(2*abs(dy(c))*2**n for n,rr in enumerate(row) for c in rr) for row in rows)
    # Value and v derivative after Leibniz, including boundary factors.
    big=q("1e49")
    assert 1e6*sums*(2*q(800).sqrt()).exp()<big
    nq=112;n=210
    quad=[((1+x)/2,w/2) for x,w in [q.legendre_p_root(nq,j,weight=True) for j in range(nq)]]
    grid=points(n)
    polys=[matdy(row) for row in rows]
    second=os.environ.get("SCHIFFER_K_STAGE")=="jet2"
    jet=os.environ.get("SCHIFFER_K_STAGE") in ("jet","jet2")
    if jet:
        js=np.load(Path(__file__).with_name("cubic_frequency_jet.npz"))["ray_k"]
        jp=[matdy(row) for row in js]
        jnorm=max(sum(2*abs(dy(c))*2**n for n,rr in enumerate(row) for c in rr) for row in js)
        assert 1e6*jnorm*(2*q(800).sqrt()).exp()<big
        big*=2
    er=[q(0),q(0)]
    for si in range(0,len(grid),6):
        vv=grid[si:si+6]
        kk=[[] for _ in range(12)]
        for v in vv:
            zp,a=co(v,1);zp-=z0
            zm,b=co(v,-1);zm=z0-zm
            basisrow=[];ops=[[] for _ in range(6)]
            for t,w in quad:
                u=v*t
                xp,da=co(u,1);xp-=z0
                xm,db=co(u,-1);xm=z0-xm
                # Left mixed, right mixed reversed within that same square,
                # first negative; conjugation supplies the complementary cases.
                for j,(sig,X,Y,D,DD,Q,Xd,Yd) in enumerate([
                    (1,zp,zm.conjugate(),zp-xp,da,xp,a,b.conjugate()),
                    (1,zm.conjugate(),zp,(zm-xm).conjugate(),db.conjugate(),xm,b.conjugate(),a),
                    (-1,zm,zm.conjugate(),zm-xm,db,xm,b,b.conjugate())]):
                    arg=sig*64*D*Y
                    p0=arg.hypgeom_0f1(1)
                    p1=arg.hypgeom_0f1(2)
                    fac=sig*8*v*w*DD
                    if second:
                        ops[j].append(sig*v*w*DD*Y*(p0/2+arg*p1))
                        ops[j+3].append(2*fac*Y*p0)
                    else:
                        ops[j].append(fac*Y*p0)
                        ops[j+3].append(sig*64*v*w*DD*Y*p1 if jet else fac*(Yd*p0+Y*sig*64*(Xd*Y+D*Yd)*p1))
                basisrow.append(basis(u))
            op=acb_mat(ops)*acb_mat(basisrow)
            bv=basis(v)
            for j in range(6):
                z=[op[j,l] for l in range(deg+1)]
                if j>=3 and not jet:
                    extra=[8*a*zm.conjugate(),8*b.conjugate()*zp,-8*b*zm.conjugate()][j-3]
                    z=[x+extra*t for x,t in zip(z,bv)]
                kk[2*j].append(z);kk[2*j+1].append([x.conjugate() for x in z])
        res_old=None
        for s in range(2):
            a,ac,b,bc,f,fc=map(acb_mat,kk[6*s:6*s+6])
            if jet and s:
                z=acb_mat(len(vv),deg+1) if second else bn(vv)
                residual=[old+v for old,v in zip(res_old,[(z+a)*jp[0]+(z+b)*jp[2],
                    (z+ac)*jp[1]+(z+bc)*jp[3],(z+f)*jp[3]+(z+fc)*jp[2]-z*jp[4]])]
            else:
                residual=[a*polys[0]+b*polys[2],ac*polys[1]+bc*polys[3],f*polys[3]+fc*polys[2]]
            if jet and not s: res_old=residual
            er[s]=max(er[s],*[norm_rows(m) for m in residual])
    gauss=4*big/q(2)**(2*nq-1)
    bounds=[interp(n,q(2),big,x+gauss) for x in er]
    if jet:
        derivative=2*n*n*(1+2*q(n+1).log()/PI)*(er[1]+gauss)+16*big*(n+1)**2/q(2)**n
        print("Jet consistency frequency derivative order",2 if second else 1,
              "value and depth derivative",bounds[1],derivative)
        if second: assert bounds[1]<q("8146") and derivative<q("7.185e8")
        else: assert bounds[1]<q(".000002") and derivative<q(".175")
    else:
        print("d_k residual: real node l1, continuous value and v-derivative",er,bounds)
        assert bounds[0]<3615 and bounds[1]<36045


if __name__=="__main__":
    run()
