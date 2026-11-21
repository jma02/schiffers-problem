"""Single-plane-wave Neumann two-disk experiment for current and determinant cuts."""

import argparse
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

from hard_convex_current_search import hankel_table


def dot(x, y):
    return (np.conj(x)*y).real


def polygon(halfspaces):
    vertices=[-50-50j,50-50j,50+50j,-50+50j]
    for n,c in halfspaces:
        clipped=[]
        for i,v in enumerate(vertices):
            prev=vertices[i-1]
            pv=dot(prev,n)-c
            cv=dot(v,n)-c
            if (pv<0)!=(cv<0):
                clipped.append(prev+pv/(pv-cv)*(v-prev))
            if cv<0:
                clipped.append(v)
        vertices=clipped
    return np.asarray(vertices)


def margin_certificate(matrix):
    """Nearest point of the sampled row convex hull using Wolfe's active-set method."""
    scales=np.maximum(np.max(abs(matrix),axis=0),1e-15)
    row=matrix/scales
    active=[int(np.argmin(np.sum(row*row,axis=1)))]
    weight=np.ones(1)
    for iteration in range(2000):
        g=weight@row[active]
        prod=row@g
        index=int(np.argmin(prod))
        if g@g<1e-18 or prod[index]>=g@g-1e-10 or index in active:
            break
        active.append(index)
        weight=np.append(weight,0)
        while True:
            aa=row[active]
            m=len(active)
            system=np.ones((m+1,m+1))
            system[:m,:m]=aa@aa.T
            system[-1,-1]=0
            rhs=np.zeros(m+1)
            rhs[-1]=1
            target=np.linalg.lstsq(system,rhs,rcond=1e-13)[0][:-1]
            if target.min()>=-1e-10:
                weight=np.maximum(target,0)
                weight/=weight.sum()
                break
            negative=target<0
            frac=np.min(weight[negative]/(weight[negative]-target[negative]))
            weight+=(target-weight)*frac
            keep=weight>1e-11
            active=[i for i,k in zip(active,keep) if k]
            weight=weight[keep]
    g=weight@row[active]
    if g@g<1e-18:
        return 0, np.zeros(len(g))
    coeff=g/(scales*max(abs(g).sum(),1e-15))
    return (matrix@coeff).min(), coeff


def moment_matrix(z,u,ux,uy,k,box,top):
    cx,cy,sx,sy=box
    x=(z.real-cx)/sx
    y=(z.imag-cy)/sy
    column=[]
    for degree in range(top+1):
        for m in range(degree+1):
            n=degree-m
            term=-u*x**m*y**n
            if m:
                term+=m/sx*ux/k**2*x**(m-1)*y**n
            if n:
                term+=n/sy*uy/k**2*x**m*y**(n-1)
            column.extend([term.real,term.imag])
    return np.array(column).T


def mixed_moment_matrix(z,u,ux,uy,k,box,top):
    cx,cy,sx,sy=box
    x=(z.real-cx)/sx
    y=(z.imag-cy)/sy
    comp=[(u.real,ux.real,uy.real),(u.imag,ux.imag,uy.imag)]
    out=[]
    for degree in range(top+1):
        for m in range(degree+1):
            n=degree-m
            h=x**m*y**n
            hx=m/sx*x**(m-1)*y**n if m else 0
            hy=n/sy*x**m*y**(n-1) if n else 0
            for v,vx,vy in comp:
                for w,wx,wy in comp:
                    out.append(h*((vx*wx+vy*wy)/k**2-v*w)+v*(hx*wx+hy*wy)/k**2)
    return np.array(out).T


class Field:
    def __init__(self, k, gap, angle, n):
        self.k = k
        self.d = np.exp(1j*np.deg2rad(angle))
        self.centers = np.array([-1j, 1j])*(1 + gap/2)
        self.h = hankel_table()
        a = np.exp(2j*np.pi*np.arange(n)/n)
        self.sources = (self.centers[:, None] + .77*a).ravel()

        def system(m, shift):
            normal = np.tile(np.exp(2j*np.pi*(np.arange(m)+shift)/m),2)
            pt = np.repeat(self.centers,m)+normal
            delta = pt[:,None]-self.sources
            _, h1 = self.h(k*abs(delta))
            mat = -k*h1*dot(delta/abs(delta), normal[:,None])
            inc = np.exp(1j*k*dot(pt,self.d))
            rhs = -1j*k*dot(normal,self.d)*inc
            return mat, rhs

        mat,rhs = system(2*n, .16)
        self.co = np.linalg.lstsq(mat,rhs,rcond=1e-12)[0]
        chk,ref = system(3*n, .51)
        self.residual = np.max(abs(chk@self.co-ref))/k

    def values(self, z, hessian=False):
        z = np.atleast_1d(z)
        rows = []
        k = self.k
        dx,dy = self.d.real,self.d.imag
        for zz in np.array_split(z,max(1,int(np.ceil(len(z)/220)))):
            delta = zz[:,None]-self.sources
            rr = np.maximum(abs(delta),.0021/k)
            nx,ny = delta.real/rr,delta.imag/rr
            h0,h1 = self.h(k*rr)
            hp = -k*h1
            inc = np.exp(1j*k*dot(zz,self.d))
            u = inc+h0@self.co
            ux = 1j*k*dx*inc+(hp*nx)@self.co
            uy = 1j*k*dy*inc+(hp*ny)@self.co
            row = [u,ux,uy]
            if hessian:
                s = hp/rr
                t = -k*k*h0-2*s
                xx = -k*k*dx*dx*inc+(s+t*nx*nx)@self.co
                xy = -k*k*dx*dy*inc+(t*nx*ny)@self.co
                yy = -k*k*dy*dy*inc+(s+t*ny*ny)@self.co
                wx=np.imag(xx.conj()*uy+ux.conj()*xy)
                wy=np.imag(xy.conj()*uy+ux.conj()*yy)
                w=np.imag(ux.conj()*uy)
                row.append(np.sqrt((w/k**2)**2 + abs((wx*ux+wy*uy)/k**4)**2))
            rows.append(np.vstack(row))
        return np.concatenate(rows,axis=1)

    def outside(self,z):
        return np.min(abs(z[...,None]-self.centers),axis=-1)>1


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--k",type=float,default=3)
    p.add_argument("--gap",type=float,default=.35)
    p.add_argument("--angle",type=float,default=13)
    p.add_argument("--n",type=int,default=46)
    p.add_argument("--step",type=float,default=.1)
    p.add_argument("--bound",type=float,default=4.8)
    p.add_argument("--cells",action="store_true")
    p.add_argument("--check-cuts",action="store_true")
    args=p.parse_args()
    f=Field(args.k,args.gap,args.angle,args.n)
    a=np.arange(-args.bound,args.bound+args.step/2,args.step)
    grid=a[:,None]+1j*a[None,:]
    ok=f.outside(grid)
    uu=np.zeros_like(grid)
    uxgrid=np.zeros_like(grid)
    uygrid=np.zeros_like(grid)
    uu[ok],uxgrid[ok],uygrid[ok]=f.values(grid[ok])
    ex = np.angle(uu[1:]*uu[:-1].conj())
    ey = np.angle(uu[:,1:]*uu[:,:-1].conj())
    idx=np.rint((ex[:,:-1]+ey[1:]-ex[:,1:]-ey[:-1])/(2*np.pi))
    idx*=ok[:-1,:-1]&ok[:-1,1:]&ok[1:,:-1]&ok[1:,1:]
    print("boundary residual/k", f.residual,"detected vortices",np.count_nonzero(idx))
    for i,j in zip(*np.nonzero(idx)):
        z=grid[i,j]+(1+1j)*args.step/2
        for _ in range(6):
            u,ux,uy=f.values([z])[:,0]
            q=np.linalg.solve([[ux.real,uy.real],[ux.imag,uy.imag]],[u.real,u.imag])
            z-=q[0]+1j*q[1]
        best_margin,best_deg=0,None
        for deg in np.arange(0,360,15):
            way=z+np.exp(1j*np.deg2rad(deg))*np.linspace(0,8,321)
            if not np.all(f.outside(way)):
                continue
            _,_,_,pfield=f.values(way,True)
            margin=pfield.real.min()
            if margin>best_margin:
                best_margin,best_deg=margin,deg
        wall_best=0
        for ctr in f.centers:
            for angle in np.arange(-60,61,10):
                wall=ctr+np.exp(1j*np.deg2rad(angle))*(z-ctr)/abs(z-ctr)
                s=np.linspace(.0005,1,241)
                path=wall+s*(z-wall)
                if not np.all(f.outside(path)):
                    continue
                _,_,_,pfield=f.values(path,True)
                wall_best=max(wall_best,(pfield.real/s).min())
        print(f"  {idx[i,j]:+.0f} ({z.real:.7f}, {z.imag:.7f}); "
              f"best ray {best_deg}deg, min wall test {best_margin:.5g}, "
              f"best wall path normalized {wall_best:.5g}")
        if args.cells:
            mask=ok.copy()
            nray=0
            halfspaces=[]
            sampled_min=1
            jx=(uu.conj()*uxgrid).imag/f.k
            jy=(uu.conj()*uygrid).imag/f.k
            for deg in np.linspace(args.angle-76,args.angle+76,39):
                normal=np.exp(1j*np.deg2rad(deg))
                project=dot(grid,normal)
                low=ok&((jx*normal.real+jy*normal.imag)<.02)
                bad_proj=project[low]
                sv=dot(z,normal)
                for sign in [-1,1]:
                    for c in sv+sign*np.arange(args.step/2,4,args.step/2):
                        if not np.any(abs(bad_proj-c)<1.25*args.step):
                            if args.check_cuts:
                                check=normal*(c+1j*np.arange(-21,21.001,.025))
                                check=check[f.outside(check)]
                                va,vx,vy=f.values(check)
                                m=(va.conj()*(vx*normal.real+vy*normal.imag)).imag.min()/f.k
                                if m<=.025:
                                    continue
                                sampled_min=min(sampled_min,m)
                            mask &= sign*(project-c)<0
                            halfspaces.append((sign*normal,sign*c))
                            nray+=1
                            break
            best=-1e32
            for alpha in np.linspace(0,np.pi,181):
                phase=np.exp(-1j*alpha)
                q=((phase*uxgrid[mask]).real**2
                   +(phase*uygrid[mask]).real**2)/f.k**2-(phase*uu[mask]).real**2
                best=max(best,q.min())
            ze=grid[mask]
            print(f"    clipped cell from {nray} candidate no-return cuts: "
                  f"x=[{ze.real.min():.3g},{ze.real.max():.3g}], "
                  f"y=[{ze.imag.min():.3g},{ze.imag.max():.3g}], "
                  f"best min rotated energy/k² {best:.5g}")
            box=((ze.real.max()+ze.real.min())/2,(ze.imag.max()+ze.imag.min())/2,
                 np.ptp(ze.real)/2,np.ptp(ze.imag)/2)
            aa=moment_matrix(ze,uu[mask],uxgrid[mask],uygrid[mask],f.k,box,4)
            ans=[margin_certificate(aa[:,:(j+1)*(j+2)]) for j in range(5)]
            margins=[item[0] for item in ans]
            print("    moment margins for degrees 0..4:", " ".join(f"{v:.4g}" for v in margins))
            if args.check_cuts:
                ax=np.arange(ze.real.min()-args.step,ze.real.max()+args.step,args.step/3)
                ay=np.arange(ze.imag.min()-args.step,ze.imag.max()+args.step,args.step/3)
                test=(ax[:,None]+1j*ay[None,:]).ravel()
                keep=f.outside(test)
                for nn,offset in halfspaces:
                    keep &= dot(test,nn)<offset
                corners=polygon(halfspaces)
                edge=(corners[:,None]*np.linspace(0,1,251)
                      +np.roll(corners,1)[:,None]*np.linspace(1,0,251)).ravel()
                edge=edge[f.outside(edge)]
                rim=(f.centers[:,None]+np.exp(2j*np.pi*np.arange(3000)/3000)).ravel()
                inside=np.ones(len(rim),dtype=bool)
                for nn,offset in halfspaces:
                    inside &= dot(rim,nn)<=offset
                test=np.r_[test[keep],edge,rim[inside]]
                vv,vx,vy=f.values(test)
                aa=moment_matrix(test,vv,vx,vy,f.k,box,4)
                test_min=[(aa[:,:(j+1)*(j+2)]@ans[j][1]).min() for j in range(2,5)]
                print("    held-out degree 2..4 minima:", " ".join(f"{t:.4g}" for t in test_min),
                      "minimum sampled current on accepted lines:", f"{sampled_min:.4g}",
                      "polygon sides:",len(corners))
                mm=mixed_moment_matrix(ze,uu[mask],uxgrid[mask],uygrid[mask],f.k,box,3)
                mm_test=mixed_moment_matrix(test,vv,vx,vy,f.k,box,3)
                mixed=[]
                for j in range(4):
                    count=2*(j+1)*(j+2)
                    _,co=margin_certificate(mm[:,:count])
                    mixed.append((mm_test[:,:count]@co).min())
                print("    mixed-wall held-out minima, degrees 0..3:",
                      " ".join(f"{x:.4g}" for x in mixed))


if __name__=="__main__":
    main()
