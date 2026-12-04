"""One-wave ellipse conormal validation on intervals in frequency and incidence."""
from pathlib import Path
from fractions import Fraction as F
from math import comb, factorial, prod
import importlib.util
import sys
import numpy as np

here=Path(__file__).resolve().parent
for parent in here.parents:
    local=parent/".publication"/"beam-validation-deps"
    if local.is_dir():
        sys.path.insert(0,str(local))
        break
from flint import arb, acb, acb_mat, ctx
loader=importlib.util.spec_from_file_location("axial",here/"ellipse-flux-check.py")
axial=importlib.util.module_from_spec(loader)
loader.loader.exec_module(axial)


def lagrange_controls(offsets):
    """Matrix mapping equispaced samples to Bernstein controls on [0,1]."""
    degree=len(offsets)-1
    result=[]
    for j in offsets:
        p=[F(1)]
        for t in offsets:
            if t!=j:
                q=[F(0)]*(len(p)+1)
                for r,coef in enumerate(p):
                    q[r]-=t*coef/(j-t)
                    q[r+1]+=coef/(j-t)
                p=q
        result.append([sum(p[l]*F(comb(r,l),comb(degree,l))
                           for l in range(r+1)) for r in range(degree+1)])
    return list(zip(*result))


def compute_weights(kc,halfwidth,angles):
    sx,sy,_=axial.init(kc)
    theta=np.arange(192)*2*np.pi/192
    p=np.array([np.cos(theta),.5*np.sin(theta)]).T
    dirs=np.array([np.cos(angles),np.sin(angles)])
    r=np.hypot(p[:,0,None]-sx,p[:,1,None]-sy)
    ts=np.arange(-2,3)/2
    ds=[]
    for t in ts:
        k=kc+halfwidth*t
        ds.append(np.linalg.lstsq(.25j*axial.initial_hankel(k*r),
                                  -np.exp(1j*k*(p@dirs)),rcond=1e-13)[0])
    power=np.linalg.solve(ts[:,None]**np.arange(5),np.reshape(ds,(5,-1))).reshape(5,len(sx),-1)
    return sx,sy,power


def verify(ktext,wtext,mode,target,all_phase_target=None):
    ctx.prec=90
    assert mode in ("all","axis")
    kc,halfwidth=arb(ktext),arb(wtext)
    kmax=kc+halfwidth
    K=int(float(kmax))+1
    assert 8 <= kc-1 and kmax < K <= 16 and 0<halfwidth<arb(".1")
    offsets=list(range(-5,7))
    matrix=lagrange_controls(offsets)
    rational=lambda f: arb(f.numerator)/f.denominator
    L=rational(max(sum(map(abs,row)) for row in matrix))
    controls=[[(j,rational(x)) for j,x in enumerate(row) if x] for row in matrix]
    directions=list(range(offsets[0],129+offsets[-1])) if mode=="all" else [0]
    angle_step=arb.pi()/256
    angles=[j*angle_step for j in directions]
    sx,sy,coeff=compute_weights(float(kc),float(halfwidth),np.array(directions)*np.pi/256)
    sources=[(arb(float(x)),arb(float(y))) for x,y in zip(sx,sy)]
    nsource,ndir=len(sources),len(angles)
    weight_matrices=[acb_mat(nsource,ndir,[acb(float(z.real),float(z.imag))
                                         for z in c.flat]) for c in coeff]
    norms=[]
    for weights in weight_matrices:
        column_bound=arb(0)
        for j in range(ndir):
            column_bound=column_bound.max(sum(abs(weights[i,j]) for i in range(nsource)))
        norms.append(column_bound)
    if mode=="axis": L=arb(1)
    A=L*sum(norms)
    outer=sum(v*halfwidth**(-l) for l,v in enumerate(norms))
    rs=arb(71)/100
    aa,bb=(3*rs+1/rs)/4,(3*rs-1/rs)/4
    assert all((x/aa)**2+(y/bb)**2<1 for x,y in sources)
    assert 1-aa>arb(".1") and A<3000
    H=lambda x,n: acb(x.bessel_j(n),x.bessel_y(n))
    assert abs(H(arb(1)/2,0))**2+abs(H(arb(1)/2,1))**2<4
    # In |k-kc|<=1, k-ODE Gronwall yields |H|,|H'|<=2 exp(2+1/8)<18.
    R=1/halfwidth
    nk=12
    outerf=3+5*outer
    outerq=3*(K+1)+5*(K+1)*outer
    remainder=lambda M: (2*nk+2)*M*R**(-nk-1)/(1-1/R)
    tf,tq=remainder(outerf),remainder(outerq)
    assert tf<arb("1e-13") and tq<arb("1e-12")
    freq_angles=[arb.pi()*(2*j+1)/(2*(nk+1)) for j in range(nk+1)]
    dir_cs=[(t.cos(),t.sin()) for t in angles]
    theta_grid=1024
    wall=[((2*arb.pi()*j/theta_grid).cos(),(2*arb.pi()*j/theta_grid).sin())
          for j in range(theta_grid)]
    geometries=[]
    for x,s in wall:
        one=[]
        for xx,yy in sources:
            dx,dy=x-xx,s/2-yy
            r=(dx*dx+dy*dy).sqrt()
            one.append((r,(dx*x/2+dy*s)/r))
        geometries.append(one)
    flux=[]
    e=arb(0)
    for l,beta in enumerate(freq_angles):
        t=beta.cos()
        k=kc+halfwidth*t
        weights=weight_matrices[-1]
        for w in reversed(weight_matrices[:-1]):
            weights=weights*t+w
        samples=[]
        for jj,((x,s),geom) in enumerate(zip(wall,geometries)):
            need=(jj%2==0)
            vs=[acb(0,arb(1)/4)*H(k*r,0) for r,_ in geom]
            f=acb_mat(1,nsource,vs)*weights
            if need:
                ds=[-acb(0,k/4)*H(k*r,1)*normal for r,normal in geom]
                q=acb_mat(1,nsource,ds)*weights
                normals=[]
            for j,(c,d) in enumerate(dir_cs):
                inc=acb(0,k*(x*c+s*d/2)).exp()
                e=e.max(abs(inc+f[0,j]))
                if need: normals.append(q[0,j]+acb(0,k*(x*c/2+s*d))*inc)
            if need: samples.append(normals)
        flux.append(samples)
        print("frequency node",l+1,"of",nk+1,"maximum grid residual",e.str(4),flush=True)
    n=310
    # Wall-strip Joukowski bound |H|<1e22 for K<=16, |k*r|<36 and |log r|<5.
    # rho=.75 and source-radius .71 give |log r|<7.
    rho=arb(3)/4
    tail=2*arb(10)**26*rho**(n+1)/(1-rho)
    tail1=tail*(n+1+rho/(1-rho))
    grid_err=(2*nk+1)*e+tf
    E=[arb(1)]
    for m in range(12):
        E.append(K*sum(comb(m,j)*E[j] for j in range(m+1)))
    errang=(angle_step**12*prod(max(abs(i),abs(1-i)) for i in offsets)/
            factorial(12)) if mode=="all" else arb(0)
    inc0=errang*E[12]
    inc1=errang*K*sum(comb(12,j)*E[j] for j in range(13))
    f0=L*(3*grid_err+4*tail)+inc0
    f1=L*(3*n*(grid_err+tail)+tail1)+inc1
    P=(2*arb.pi()).sqrt()*(2*(4+arb(2).sqrt())*f1+4*(K+arb(1)/2)*f0)
    width=arb(1)/32768
    # For kr>.8: |H''|<4.5, |H'''|<11. Use 5 and 14.
    second=K*(1+3*K+K*K)+(K*A/4)*(14*K*K+3*5*K*11+2*331)
    err=P/(2*width).sqrt()+second*width**2/6+inc1+L*tq
    print("coefficient sums",*[v.str(6) for v in norms])
    print("angular norm",L.str(6),"full trace",f0.str(7),"theta derivative",f1.str(7),
          "normal L2",P.str(7),"mean window error",err.str(7),flush=True)
    print("freq interpolation remainder f,q:",tf.str(5),tq.str(5))
    assert err<arb(".02")
    cheb=acb_mat(nk+1,nk+1,[(1 if b==0 else 2)*(b*beta).cos()/(nk+1)
                             for b in range(nk+1) for beta in freq_angles])
    cuts=4
    # T_m on each equal frequency subinterval.
    intervals=[]
    for j in range(cuts):
        t0=arb(-1)+arb(2*j)/cuts
        t1=arb(-1)+arb(2*j+2)/cuts
        # monotonic acos; cos encloses all intermediate arguments.
        ang=t1.acos().union(t0.acos())
        intervals.append([(r*ang).cos() for r in range(nk+1)])
    qboxes=[[] for _ in range(cuts)]
    for jj in range(len(flux[0])):
        cm=cheb*acb_mat(nk+1,ndir,[z for f in flux for z in f[jj]])
        for boxes,tm in zip(qboxes,intervals):
            boxes.append([sum(cm[r,i]*tm[r] for r in range(nk+1)) for i in range(ndir)])
    phases=[acb(0,arb.pi()*j/128).exp() for j in range(128)]
    full_phases=[acb(0,(arb.pi()*j/128).union(arb.pi()*(j+1)/128)).exp()
                 for j in range(128)]
    def signcounts(values,rotations):
        counts=[]
        for rot in rotations:
            signs=[]
            for z in values:
                v=(rot*z).real
                if v>err: signs.append(1)
                elif v< -err: signs.append(-1)
            counts.append(sum(a!=b for a,b in zip(signs,signs[1:]+signs[:1])))
        return counts
    minimum=512
    uniform=512
    for boxes in qboxes:
        if mode=="axis":
            values=[r[0] for r in boxes]
            minimum=min(minimum,max(signcounts(values,phases)))
            if all_phase_target is not None:
                uniform=min(uniform,min(signcounts(values,full_phases)))
            continue
        for i in range(128):
            values=[]
            for row in boxes:
                hull=[sum(row[i+j]*b for j,b in line) for line in controls]
                low=hull[0].real
                imag=hull[0].imag
                for z in hull[1:]:
                    low=low.union(z.real)
                    imag=imag.union(z.imag)
                values.append(acb(low,imag))
            minimum=min(minimum,max(signcounts(values,phases)))
            if all_phase_target is not None:
                uniform=min(uniform,min(signcounts(values,full_phases)))
        print("running minimum",minimum,flush=True)
    print("Certified minimum over",mode,"incidence/frequency boxes of best cyclic count",minimum)
    assert minimum>=target
    if all_phase_target is not None:
        print("Certified minimum over all real phase projections",uniform)
        assert uniform>=all_phase_target


if __name__=="__main__":
    args=sys.argv[1:]
    verify(args[0],args[1],args[2],int(args[3]),int(args[4]) if len(args)>4 else None)
