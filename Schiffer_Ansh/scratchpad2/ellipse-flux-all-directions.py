"""Validate native ellipse conormal signs at all incident directions."""
from pathlib import Path
import importlib.util
import sys
import numpy as np

here = Path(__file__).resolve().parent
for parent in here.parents:
    local = parent / ".publication" / "beam-validation-deps"
    if local.is_dir():
        sys.path.insert(0, str(local))
        break
from flint import arb, acb, acb_mat, ctx
loader = importlib.util.spec_from_file_location("axial", here/"ellipse-flux-check.py")
axial = importlib.util.module_from_spec(loader)
loader.loader.exec_module(axial)


def init(k, angle_indices):
    sx, sy, _ = axial.init(k)
    theta = np.arange(192)*2*np.pi/192
    p = np.array([np.cos(theta), .5*np.sin(theta)]).T
    alpha = np.array(angle_indices)*np.pi/256
    directions = np.array([np.cos(alpha),np.sin(alpha)])
    r = np.hypot(p[:,0,None]-sx,p[:,1,None]-sy)
    g = np.linalg.lstsq(.25j*axial.initial_hankel(k*r),
                        -np.exp(1j*k*(p@directions)), rcond=1e-13)[0]
    return sx, sy, g


def verify():
    ctx.prec = 80
    k = arb(6851763375)/10**9
    delta = arb(35)/10**9
    step = arb.pi()/256
    ids = list(range(-1,130))
    sx,sy,g = init(float(k), ids)
    sources = [(arb(float(x)),arb(float(y))) for x,y in zip(sx,sy)]
    n_sources,n_directions = g.shape
    weights = acb_mat(n_sources,n_directions,
                      [acb(float(z.real), float(z.imag)) for z in g.flat])
    A0 = arb(0)
    for j in range(n_directions):
        A0=A0.max(sum(abs(weights[i,j]) for i in range(n_sources)))
    assert A0<77
    A=5*A0/4
    rho_sources=arb(71)/100
    a,b=(3*rho_sources+1/rho_sources)/4,(3*rho_sources-1/rho_sources)/4
    assert all((x/a)**2+(y/b)**2<1 for x,y in sources)
    assert 1-a>arb(1)/10
    def H(z,n):
        return acb(z.bessel_j(n), z.bessel_y(n))
    assert abs(H(arb(1)/2,0))**2+abs(H(arb(1)/2,1))**2<4
    directions=[((i*step).cos(),(i*step).sin()) for i in ids]
    residual=arb(0)
    samples=[]
    ngrid=1024
    for jj in range(ngrid):
        th=2*arb.pi()*jj/ngrid
        x,s=th.cos(),th.sin()
        vals=[]
        ders=[]
        for xx,yy in sources:
            dx,dy=x-xx,s/2-yy
            r=(dx*dx+dy*dy).sqrt()
            vals.append(acb(0,arb(1)/4)*H(k*r,0))
            if jj%4 == 0:
                ders.append(-acb(0,k/4)*H(k*r,1)*(dx*x/2+dy*s)/r)
        val=acb_mat(1,n_sources,vals)*weights
        if ders:
            der=acb_mat(1,n_sources,ders)*weights
            normal_row=[]
        for j,(c,d) in enumerate(directions):
            inc=acb(0,k*(x*c+s*d/2)).exp()
            residual=residual.max(abs(val[0,j]+inc))
            if ders:
                normal_row.append(der[0,j]+acb(0,k*(x*c/2+s*d))*inc)
        if ders:
            samples.append(normal_row)
    rho=arb(4)/5
    n=255
    tail=2*10**11*rho**(n+1)/(1-rho)
    tail1=tail*(n+1+rho/(1-rho))
    interp=step**4/24
    f0=5*(3*residual+4*tail)/4+interp*4809+delta*(1+A)
    f1=5*(3*n*(residual+tail)+tail1)/4+interp*50134+delta*(8+8*A)
    dtn=(2*arb.pi()).sqrt()*((4+arb(2).sqrt())*2*f1+30*f0)
    width=arb(1)/1024
    second=500+(7*A/4)*(49*14+7*5*11+2*7*5*11+2*331)
    error=dtn/(2*width).sqrt()+second*width**2/6+delta*(8+8*A)+interp*50134
    print("A0",A0.str(9),"grid residual",residual.str(9),
          "F0",f0.str(9),"Ftheta",f1.str(9),flush=True)
    print("Normal L2",dtn.str(9),"mean approximation error",error.str(9),
          flush=True)
    assert error < arb(".13")
    nphase=128
    phases=[acb(0,(arb.pi()*j/nphase).union(arb.pi()*(j+1)/nphase)).exp()
            for j in range(nphase)]
    min_uniform,min_choice=256,256
    for i in range(128):
        bounds=[]
        for row in samples:
            z0,z1,z2,z3=row[i:i+4]
            # Bernstein controls of four-point cubic on the central interval.
            c1=z1+(-z0/3-z1/2+z2-z3/6)/3
            c2=z2-(z0/6-z1+z2/2+z3/3)/3
            re=z1.real.union(c1.real).union(c2.real).union(z2.real)
            im=z1.imag.union(c1.imag).union(c2.imag).union(z2.imag)
            bounds.append(acb(re,im))
        counts=[]
        for rot in phases:
            signs=[]
            for z in bounds:
                p=(rot*z).real
                if p>error: signs.append(1)
                if p< -error: signs.append(-1)
            counts.append(sum(a != b for a,b in zip(signs,signs[1:]+signs[:1])))
        min_uniform=min(min_uniform,min(counts))
        min_choice=min(min_choice,max(counts))
    print("Minimum cyclic count over direction/phase boxes",min_uniform)
    print("Minimum over direction boxes of their best phase box",min_choice)
    assert min_uniform >= 6 and min_choice >= 10


if __name__=="__main__":
    verify()
