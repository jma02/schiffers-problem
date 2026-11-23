"""Interval proof for one fixed 96-angle Gaussian applied at every individual incidence."""
import importlib.util
from math import factorial
from pathlib import Path
import sys

from flint import acb, arb, ctx


def module(filename, name):
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(filename))
    result=importlib.util.module_from_spec(spec)
    sys.modules[name]=result
    spec.loader.exec_module(result)
    return result


trial=module("gaussian-fixed-receiver-all-incidences.py","dual_fit")
base=module("gaussian-beam-certified-ovals.py","real_ovals")
special=module("soft-cubic-mfs448-residual.py","hankel_series")
ctx.prec=336
pi=arb.pi()
I=acb(0,1)
k=16
angular_count=65536
degree=128
samples=4096


def dyadics(xs):
    return [acb(float(z.real),float(z.imag)) for z in xs]


def verify():
    outer,inner=trial.m.geometry(16)
    full=[base.ExactCurve(("0","0"),"2", ((".32",".22"),(".16",".85"),(".045","-.41"))),
          base.ExactCurve((".10","-.57"),".66", ((".10","-.45"),(".038","1.1")))]
    omega0,weights0=trial.m.beam_data(0j,0,36,96)
    focus0=outer.f(trial.np.exp(2.12j))
    focus=full[0].frame(arb("2.12"))[0]
    omega=[(2*pi*I*j/96).exp() for j in range(96)]
    raw=[(36*(w.real-1)).exp() for w in omega]
    normalization=sum(raw)
    weights=[v/normalization for v in raw]
    table={j:special.fundamental_taylor(arb(j)/8) for j in range(4,650)}
    # Real centers >=.5. On complex disks of radius .25, the differential
    # equation and the decreasing real Hankel energy bound |Phi| by 5.
    assert sum(a*a for a in [arb(".5").bessel_j(0),arb(".5").bessel_y(0),
                               arb(".5").bessel_j(1),arb(".5").bessel_y(1)]) < 9
    assert 3*(arb("1.25")).exp()/4 < 5
    ratio=arb(".063")/arb(".25")
    point_error=5*ratio**(special.degree+1)/(1-ratio)
    signed=[]
    field_errors=[]
    for idx,(shape,curve,h,r,speed) in enumerate([
        (outer,full[0],arb("1.50"),arb("2.53"),arb("2.78")),
        (inner,full[1],arb(".49"),arb(".80"),arb(".84"))]):
        src,coeff,_=trial.fit_wall(shape,320,focus0,omega0,weights0)
        src,coeff=dyadics(src),dyadics(coeff)
        mass=sum(map(abs,coeff))
        assert mass < 201
        curve.geometry(2048,h,r,speed)
        for j,p in enumerate(src):
            assert abs(p-curve.center-arb(".9")*(curve.frame(2*pi*j/len(src))[0]-curve.center))<arb("1e-12")
        u=arb(1)/64
        shift=curve.radius*(u.exp()-1)+sum(abs(a)*((j*u).exp()-1) for j,a in enumerate(curve.terms,1))
        rmin=arb(".1")*h-arb("1e-12")
        real_min=k*(rmin-shift)*(1-(shift/rmin)**2).sqrt()
        delta=k*(2*shift+shift**2/rmin)
        assert real_min>arb(".5")
        strip_bound=(k*shift).exp()+mass*3/4*((1+1/real_min)*delta).exp()
        assert strip_bound<3500
        square=arb(0)
        for j in range(samples):
            z=curve.frame(2*pi*j/samples)[0]
            y=sum(b*(-I*k*((z-focus)*w.conjugate()).real).exp() for b,w in zip(weights,omega))
            for p,c in zip(src,coeff):
                arg=k*abs(z-p)
                index=round(8*float(arg.mid()))
                dx=arg-arb(index)/8
                assert abs(dx)<arb(".063")
                y-=c*table[index](dx)
            square+=(abs(y).upper()+mass*point_error)**2
        # Apply the trapezoid bound to the holomorphic continuation of b*b#.
        rms=(square/samples+2*strip_bound**2/((samples*u).exp()-1)).sqrt()
        loss=base.pressure_constant(speed,h,r)*rms
        print("wall",idx,"RMS upper",rms.upper(),"all-incidence error",loss.upper(),flush=True)
        field_errors.append(loss)
        sg=1 if idx==0 else -1
        signed.extend((p,sg*c) for p,c in zip(src,coeff))
    # Jacobi-Anger coefficients of sum_l c_l exp(ik d(alpha).p_l).
    # The rephased dipole trial uses the same receiver weights at every angle.
    modes=[acb(0) for _ in range(2*degree+1)]
    inner_modes=[acb(0) for _ in modes]
    for idx,(p,c) in enumerate(signed):
        x=k*abs(p)
        unit=p.conjugate()/abs(p)
        w=I*unit
        wc=I*unit.conjugate()
        a=b=acb(1)
        for n in range(degree+1):
            v=c*x.bessel_j(n)
            modes[degree+n]+=a*v
            if n: modes[degree-n]+=b*v
            if idx>=320:
                inner_modes[degree+n]+=a*v
                if n: inner_modes[degree-n]+=b*v
            a*=w
            b*=wc
    max_arg=k*max(abs(p).upper() for p,c in signed)
    mass=sum(abs(c) for p,c in signed)
    tail=2*mass*(max_arg/2)**(degree+1)/factorial(degree+1)/(1-max_arg/(2*(degree+2)))
    assert tail<arb("1e-40")
    freq=[acb(0)]*angular_count
    for n in range(-degree,degree+1):
        freq[(-n)%angular_count]=modes[degree+n]
    vals=acb.dft(freq)
    second=sum(n**2*abs(modes[degree+n]) for n in range(-degree,degree+1))
    curvature_error=second*(2*pi/angular_count)**2/8
    # A complex chord is within half its length of its midpoint.
    chord=min(((abs(a+b)-abs(a-b))/2).lower() for a,b in zip(vals,vals[1:]+vals[:1]))
    margin=chord-curvature_error-tail-sum(field_errors)
    print("chord lower",chord,"curvature",curvature_error,"all-incidence exact scalar gap",margin.lower(),flush=True)
    assert margin>arb(".0028")
    # Recover the two actual magnitude curves separately. The coefficients
    # of the inner curve use the opposite common sign, immaterial to modulus.
    def arc_bounds(co):
        vec=[acb(0)]*angular_count
        for n in range(-degree,degree+1):
            vec[(-n)%angular_count]=co[degree+n]
        values=acb.dft(vec)
        remainder=sum(n*n*abs(co[degree+n]) for n in range(-degree,degree+1))*(2*pi/angular_count)**2/8+tail
        return values, remainder
    ov,oe=arc_bounds([a-b for a,b in zip(modes,inner_modes)])
    iv,ie=arc_bounds(inner_modes)
    cost=oe+field_errors[0]
    lows=[((abs(a+b)-abs(a-b))/2-cost).lower() for a,b in zip(ov,ov[1:]+ov[:1])]
    cost=ie+field_errors[1]
    highs=[(max(abs(a).upper(),abs(b).upper())+cost).upper() for a,b in zip(iv,iv[1:]+iv[:1])]
    assert min(lows)>0
    magnitude_gap=min((a-b).lower() for a,b in zip(lows,highs))
    ratio=max((b/a).upper() for a,b in zip(lows,highs))
    print("all-incidence physical magnitude gap",magnitude_gap,"max inner/outer magnitude ratio",ratio)
    assert magnitude_gap>arb(".0025") and ratio<arb(".05")


if __name__=="__main__":
    verify()
