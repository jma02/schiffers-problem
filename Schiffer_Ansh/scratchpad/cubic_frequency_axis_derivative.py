"""Native ray first-frequency derivative bound, uniform in phase and depth."""
from cubic_incidence_transfer_certificate import (
    q,acb,acb_mat,PI,I,co,z0,model,L,dy,matdy,norm_rows,modal_inc,points,interp,basis)
from pathlib import Path
import numpy as np
import os


def run():
    sources=list(map(dy,model['sources']))
    coeff=matdy(model['coefficients'])
    assert sum(abs(dy(z)) for z in model['coefficients'].flat)<11500
    rho=q("1.15");n=240
    for j in range(256):
        a=q((2*j+1)*PI/256,(PI/256).upper())
        w=(rho*(I*a).exp()+1/(rho*(I*a).exp())+2)/4
        z,d=co(w,1)
        assert z.real>q("2.27") and abs(z)<q("3.6") and abs(z-z0)<q("1.25") and abs(d)<3
    h=q(10).exp()*(2/(PI*q(".005"))).sqrt()
    src=11500*2*3*6*h
    cinc=(8*(q("1.25")*q(".1").exp()+2*q("2.53")*q(".1").sinh())).exp()
    iv=2/(1-(-q(".1")).exp())*3*q(".1").exp()/2*cinc*(1+16*4*q(".1").exp())
    big=src+iv
    assert big<q("2e11")
    second=os.environ.get("SCHIFFER_K_STAGE")=="jet2"
    jet=os.environ.get("SCHIFFER_K_STAGE") in ("jet","jet2")
    if jet:
        extra=np.load(Path(__file__).with_name("cubic_frequency_jet.npz"))
        dcoeff=matdy(extra["sources_k"])
        dp=[matdy(a) for a in extra["ray_k"][:2]]
        assert sum(abs(dy(z)) for z in extra["sources_k"].flat)<260000
        big+=260000*32*3*6*h*101/(16*q(".046"))
        big+=max(sum(2*abs(dy(z))*n*n*rho**n for n,row in enumerate(m) for z in row)
                 for m in extra["ray_k"][:2])
        n=320
        if second: big=q("1e17")
    worst=q(0)
    grid=points(n)
    for start in range(0,n+1,12):
        vv=grid[start:start+12]
        mat=[[],[]]; base=[[],[]];inc=[[],[]]
        for v in vv:
            z,d=co(v,1)
            h0=[[],[]];h1=[[],[]]
            for y in sources:
                w=16*((z-y)*(z0-y).conjugate()).sqrt()
                j,yy=w.bessel_j(0),w.bessel_y(0)
                fac=2*I*d*(z0-y).conjugate()
                h0[0].append(fac*(j+I*yy))
                h0[1].append(-fac.conjugate()*(j.conjugate()+I*yy.conjugate()))
                if jet:
                    j1,y1=w.bessel_j(1),w.bessel_y(1)
                    g=32*I*d*(z0-y).conjugate()/w
                    if second:
                        h1[0].append(2*h0[0][-1]);h1[1].append(2*h0[1][-1])
                        h0[0][-1]=(h0[0][-1]-fac*w*(j1+I*y1))/16
                        h0[1][-1]=(h0[1][-1]+fac.conjugate()*w.conjugate()*(j1.conjugate()+I*y1.conjugate()))/16
                    else:
                        h1[0].append(g*(j1+I*y1))
                        h1[1].append(-g.conjugate()*(j1.conjugate()+I*y1.conjugate()))
            mat[0].append(h0[0]);mat[1].append(h0[1])
            if jet:
                base[0].append(h1[0]);base[1].append(h1[1])
            a=modal_inc(z,z0.conjugate(),L+2+int(second));b=modal_inc(z0,z.conjugate(),L+2+int(second))
            if second:
                for i,(s,p,pp,d0,vals) in enumerate([(0,z,z0.conjugate(),d,a),(2,z0,z.conjugate(),d.conjugate(),b)]):
                    inc[i].append([-d0/2*(p*vals[j+s+1]+pp*vals[j+s+3]+4*I*(
                        p**2*vals[j+s]+2*p*pp*vals[j+s+2]+pp**2*vals[j+s+4])) for j in range(2*L+1)])
            else:
                inc[0].append([I*d/2*a[j+1]-4*d*(z*a[j]+z0.conjugate()*a[j+2]) for j in range(2*L+1)])
                inc[1].append([I*d.conjugate()/2*b[j+3]-4*d.conjugate()*(z0*b[j+2]+z.conjugate()*b[j+4]) for j in range(2*L+1)])
        for i in range(2):
            val=acb_mat(mat[i])*coeff+acb_mat(inc[i])
            if jet:
                val+=acb_mat(base[i])*dcoeff
                if not second: val-=acb_mat([basis(v,True) for v in vv])*dp[i]
            worst=max(worst,norm_rows(val))
    # Derivative index shifts cost two angular modes in the tail.
    j=L-1
    tail=2*(3+16*3*4)*q("28.8")**j/q.fac_ui(j)*(64*q("3.6")*q("2.53")/(j+1)).exp()/(1-q("28.8")/(j+1))
    if second:
        j=L-2
        tail=2000*q("28.8")**j/q.fac_ui(j)*(64*q("3.6")*q("2.53")/(j+1)).exp()/(1-q("28.8")/(j+1))
    upper=interp(n,rho,big,worst)+tail
    print("All-azimuth native trial depth slope, frequency derivative order",
          2 if second else 1,"nodal and uniform",worst,upper)
    assert upper<(q("1.011e6") if second else (q(".1") if jet else q("29057")))


if __name__=="__main__":
    run()
