"""Two or three fixed Gaussian presets give uniform phase-independent inner ceilings."""
from pathlib import Path
import importlib.util
import sys

from flint import acb, arb, ctx


p=Path(__file__).with_name("gaussian-fixed-receiver-all-incidences-certified.py")
sp=importlib.util.spec_from_file_location("single_check",p)
single=importlib.util.module_from_spec(sp)
sp.loader.exec_module(single)
base,trial,hankel=single.base,single.trial,single.special
ctx.prec=336
pi=arb.pi()
ii=acb(0,1)
settings=[(22,21),(7,52),(6,2),(5,38),(14,28)]


def main():
    D,K=trial.m.geometry(16)
    outer=base.ExactCurve(("0","0"),"2", ((".32",".22"),(".16",".85"),(".045","-.41")))
    inner=base.ExactCurve((".10","-.57"),".66", ((".10","-.45"),(".038","1.1")))
    outer.geometry(2048,arb("1.5"),arb("2.53"),arb("2.78"))
    inner.geometry(2048,arb(".49"),arb(".80"),arb(".84"))
    n=192
    directions=[(ii*2*pi*j/96).exp() for j in range(96)]
    cc=[]; weights=[]; centers=[]
    for b,j in settings:
        bf=2*trial.np.pi*b/24
        pf=D.f(trial.np.exp(2j*trial.np.pi*j/96))
        om,ww=trial.m.beam_data(pf,bf,36,96)
        src,c,_=trial.fit_wall(D,n,pf,om,ww)
        cc.append(single.dyadics(c))
        axis=(ii*2*pi*b/24).exp()
        raw=[(36*((w*axis.conjugate()).real-1)).exp() for w in directions]
        norm=sum(raw)
        weights.append([r/norm for r in raw])
        centers.append(outer.frame(2*pi*j/96)[0])
    src=single.dyadics(src)
    for j,p in enumerate(src):
        assert abs(p-arb(".9")*outer.frame(2*pi*j/n)[0]) < arb("1e-12")
    mass=[sum(map(abs,c)) for c in cc]
    assert max(mass)<1500
    def tests(z):
        return [sum(w*(-16*ii*((z-p)*d.conjugate()).real).exp() for w,d in zip(ww,directions))
                for ww,p in zip(weights,centers)]
    # Physical charges of a real plane wave on the inner wall obey the same
    # explicit star-shaped Morawetz constant at every incidence.
    Ni=4096
    maxima=[arb(0)]*len(settings)
    for j in range(Ni):
        z=inner.frame(2*pi*j/Ni)[0]
        maxima=[max(a,abs(b).upper()) for a,b in zip(maxima,tests(z))]
    second=16*arb(".92")+16**2*arb(".84")**2
    ci=base.pressure_constant(arb(".84"),arb(".49"),arb(".80"))
    caps=[ci*(a+second*(2*pi/Ni)**2/8) for a in maxima]
    # One collocation-residual evaluation for all five dual incident fields.
    samples=2048
    table={j:hankel.fundamental_taylor(arb(j)/8) for j in range(16,650)}
    ratio=arb(".126")
    rem=3*ratio**(hankel.degree+1)/(1-ratio)
    squares=[arb(0)]*len(settings)
    for j in range(samples):
        z=outer.frame(2*pi*j/samples)[0]
        row=[]
        for p in src:
            x=16*abs(z-p)
            l=round(8*float(x.mid()))
            dx=x-arb(l)/8
            assert abs(dx)<arb(".063")
            row.append(table[l](dx))
        y=tests(z)
        for h,c in enumerate(cc):
            res=y[h]-sum(a*b for a,b in zip(row,c))
            squares[h]+=(abs(res).upper()+mass[h]*rem)**2
    # On width 1/32, each continued coordinate moves by <.089.
    # The geometric mean of any two numbers in the disk B(r,.089) stays
    # in it since log B(r,.089) is convex. Rotated Hankel integral then bounds
    # |H0(w)| by exp(|Im w|) sqrt(2/(pi Re w)).
    shift=arb(".089")
    real_min=16*(arb(".149999999")-shift)
    strip=(16*shift).exp()*(1+1500*(2/(pi*real_min)).sqrt()/4)
    loss=[base.pressure_constant(arb("2.78"),arb("1.50"),arb("2.53"))*
          (sq/samples+2*strip**2/((arb(samples)/32).exp()-1)).sqrt() for sq in squares]
    # Compute the angle-dependent far readings with a common Jacobi-Anger basis.
    N=8192; deg=100
    coeffs=[[acb(0)]*(2*deg+1) for _ in settings]
    for j,p in enumerate(src):
        x=16*abs(p)
        w=p.conjugate()/abs(p)
        a=b=acb(1)
        for order in range(deg+1):
            J=x.bessel_j(order)
            for row,c in zip(coeffs,cc):
                row[deg+order]+=a*J*c[j]
                if order: row[deg-order]+=b*J*c[j]
            a*=ii*w
            b*=ii*w.conjugate()
    from math import factorial
    xmax=16*max(abs(p).upper() for p in src)
    tail=2*max(mass)*(xmax/2)**(deg+1)/factorial(deg+1)/(1-xmax/(2*(deg+2)))
    assert tail<arb("1e-25")
    margins=[]
    for row,err,cap in zip(coeffs,loss,caps):
        vec=[acb(0)]*N
        for i in range(-deg,deg+1):
            vec[(-i)%N]=row[deg+i]
        vals=acb.dft(vec)
        second=sum(i**2*abs(row[deg+i]) for i in range(-deg,deg+1))
        cost=err+cap+tail+second*(2*pi/N)**2/8
        margins.append([((abs(a+b)-abs(a-b))/2-cost).lower() for a,b in zip(vals,vals[1:]+vals[:1])])
    for a,b,bound in [(0,2,2),(2,5,8)]:
        lower=min(max(entries) for entries in zip(*margins[a:b]))
        print("presets",settings[a:b],"inner phase-independent caps",[float(c) for c in caps[a:b]],
              "outer physical errors",[float(c) for c in loss[a:b]],"uniform margin",lower,flush=True)
        assert lower>bound


if __name__=="__main__": main()
