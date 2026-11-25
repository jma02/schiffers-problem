"""Conservative explicit frequency band obtained from the unmodified k16 bank.

Arguments match cubic_incidence_transfer_certificate.py, with stage 'band'
and path 0, optionally followed by a decimal frequency half width.
"""
import os
import sys
from pathlib import Path
import numpy as np
from cubic_incidence_transfer_certificate import q,acb_mat,PI,co,z0,rows,dy,model,path
import cubic_incidence_angle_cover as fixed


def maxq(*x): return max(a.upper() for a in x)
def minq(*x): return min(a.upper() for a in x)


def run(delta):
    assert path==0 and delta<q(".001")
    k=16+delta
    kappa=k*k/4
    n=256
    strength=sum(abs(dy(c)) for c in model['coefficients'].flat).upper()
    assert strength<11500
    second=os.environ.get("SCHIFFER_K_STAGE")=="jet2"
    jet=os.environ.get("SCHIFFER_K_STAGE") in ("jet","jet2")
    extra_strength=q(0); quotient_jet=q(0); terminal_jet=q(0); ray_jet=q(0)
    qcost=[]
    if jet:
        archive=np.load(Path(__file__).with_name("cubic_frequency_jet.npz"))
        extra_strength=sum(abs(dy(c)) for c in archive["sources_k"].flat)
        ray_jet=max(2*sum(abs(dy(c)) for c in m.flat) for m in archive["ray_k"])
        row=archive["ray_k"][-1]
        # Use exact Arb values in the backward coefficient recurrence.
        nr,nl=row.shape
        qcoef=[]
        for l in range(nl):
            coeff=[dy(c) for c in row[:,l]]
            qq=[q(0)]*(nr+2)
            for i in range(nr-1,1,-1): qq[i-1]=4*coeff[i]-2*qq[i]-qq[i+1]
            qq[0]=2*coeff[1]-qq[1]-qq[2]/2
            quotient_jet+=sum(abs(z) for z in qq)
            terminal_jet+=abs(sum(2*i*i*c for i,c in enumerate(coeff)))
            qcoef.append(qq[:nr-1])
        assert quotient_jet<5162 and terminal_jet<59690 and extra_strength<260000
        if second:
            coeffs=acb_mat(qcoef).transpose()
            cells=512;hv=q(1)/(2*cells)
            a=[];d=[]
            for i in range(cells):
                t=q(2*i+1)/cells-1
                Tn=[q(1),t];D=[q(0),2*hv]
                for j in range(2,nr-1):
                    D.append(2*t*D[-1]-D[-2]+4*hv*Tn[-1]);Tn.append(2*t*Tn[-1]-Tn[-2])
                a.append(Tn);d.append(D)
            value=acb_mat(a)*coeffs; slope0=acb_mat(d)*coeffs
            rem=sum(2*hv**2*j*j*(j*j-1)/3*sum(abs(col[j]) for col in qcoef) for j in range(nr-1))
            qcost=[sum(abs(value[i,j])+abs(slope0[i,j]) for j in range(nl))+rem for i in range(cells)]
    # On the wall strip 1/32, distance moves by <.089 from real [.14999,4.81].
    # Bound d/dk of the incident plane and each frozen fundamental kernel.
    axis_sep=q(".14999")-q(".089")
    strip_arg=(16-delta)*axis_sep
    hs=(k*q(".089")).exp()*(2/(PI*strip_arg)).sqrt()*(1+1/(2*strip_arg))
    wall_lip=3*(k*q(".089")).exp()+strength*5*hs/4
    sup0=[q("3.309e-11"),q("3.509e-9"),q("5.773e-7")]
    rms0=[q("3.403e-12"),q("2.634e-10")]
    sup=[v+delta*wall_lip*c for v,c in zip(sup0,[1,32,2048])]
    rms=[v+delta*wall_lip*c for v,c in zip(rms0,[1,32])]
    if os.environ.get("SCHIFFER_K_STAGE","0")!="0":
        # These caps are verified by cubic_frequency_wall_derivative.py.
        # |d_k^2 H0(k r)| <= |r|² (|H0|+|H1|/|kr|).
        h0=(k*q(".089")).exp()*(2/(PI*strip_arg)).sqrt()
        wall_second=9*(k*q(".089")).exp()+(strength+delta*extra_strength)*25*(h0+hs/strip_arg)/4+2*extra_strength*5*hs/4
        sw=([q(".000005"),q(".005"),q("5.2")] if jet else [481,7900,178000])
        rw=([q(".000005"),q(".005")] if jet else [60,1010])
        sup=[v+delta*f+delta**2*wall_second*c/2 for v,f,c in zip(sup0,sw,[1,32,2048])]
        rms=[v+delta*f+delta**2*wall_second*c/2 for v,f,c in zip(rms0,rw,[1,32])]
        if second:
            h3=(1+2/strip_arg**2)*hs+h0/strip_arg
            wall_third=27*(k*q(".089")).exp()+(strength+delta*extra_strength)*125*h3/4+3*extra_strength*25*(h0+hs/strip_arg)/4
            sup=[v+delta*f+delta**2*ff/2+delta**3*wall_third*c/6 for v,f,ff,c in zip(sup0,sw,[17100,272000,5950000],[1,32,2048])]
            rms=[v+delta*f+delta**2*ff/2+delta**3*wall_third*c/6 for v,f,ff,c in zip(rms0,rw,[2270,37300],[1,32])]
    # Star-shaped multiplier for the current frequency and real wall data.
    m,M,r,h=map(q,["1.225","2.775","2.53","1.5"])
    length=2*PI*M
    f0,f1,f2=sup
    r0,r1=rms
    b=(length/h).sqrt()*(r*r1/m+(q(".5")+k*r)*r0)
    c=length*r*(r1/m)**2
    pressure=b+(b*b+c).sqrt()
    split=q(1)/128
    kernel=q("8.3")*PI/(8*m)
    hypersingular=2*kernel*(split*f2+2*f1*(PI/split).log()+PI*q("3.365")/m*f1)+291*f0
    wall_grad=2*hypersingular+41*pressure+f1/m
    measuring=2*(length/h).sqrt()*pressure+20*length*r0
    energy=(c+length/h*(r*r1/m+(q(".5")+4*k)*r0)**2).sqrt()
    grad=q(2).sqrt()*(maxq(wall_grad,measuring)+4*k*k*energy/(2*PI).sqrt())
    def L(sg):
        result=[]
        for i in range(n):
            pt,d=co(q(q(2*i+1)/(2*n),q(1)/(2*n)),sg)
            if sg==1:
                assert pt.real>q("2.46") and abs(pt-z0)<q(".76") and abs(pt)<4
            result.append((abs(d)/n).upper())
        return result
    plus,minus=L(1),L(-1)
    def acc(vals):
        out=[q(0)]
        for z in vals: out.append(out[-1]+z)
        return out
    lp,lm=acc(plus),acc(minus)
    # Native positive-characteristic trial derivative changes with k.
    # d_k d_v Phi(k sqrt((z-y)(bar z0-bar y))) =
    #           -i k z'(bar z0-bar y) H0(k rho)/8.
    # Both real source gaps >.236 on the whole path; each factor length <6.
    haxis=(k*q(".76")/2).exp()*(2/(PI*(16-delta)*q(".236")**2/6)).sqrt()
    dmax=n*max(plus)
    inc_axis=dmax/2*(1+k*3)*(k*q(".76")/2).exp()
    ax_lip=inc_axis+strength*k*dmax*6*haxis/8
    aerr=q("2.56e-8")+delta*ax_lip
    if os.environ.get("SCHIFFER_K_STAGE","0")=="2" or jet:
        # Differentiate k H0(kρ) once in the frozen-source formula.
        arg=(16-delta)*q(".236")**2/6
        h1=haxis*(1+1/(2*arg))
        secax=inc_axis*12+(strength+delta*extra_strength)*dmax*6/8*(haxis+k*6*h1)
        secax+=2*extra_strength*k*dmax*6*haxis/8
        aerr=q("2.56e-8")+delta*(q(".1") if jet else 29057)+delta**2*secax/2
        if second:
            thirdax=inc_axis*100+(strength+delta*extra_strength)*dmax*6/8*(12*h1+k*36*(haxis+h1/arg))
            thirdax+=3*extra_strength*dmax*6/8*(haxis+k*6*h1)
            aerr=q("2.56e-8")+delta*q(".1")+delta**2*q("1.011e6")/2+delta**3*thirdax/6
    # Any normalized polynomial on its real interval costs <=2 sum|c_nl|.
    ab=[2*sum(abs(dy(c)) for c in row.flat) for row in rows]
    val=[];slope=[]
    for j in range(n):
        p,mm=lp[j+1],lm[j+1]
        # Uniform speeds for current interval's derivative; total arclength
        # bounds all endpoint differences and integrals.
        ep,em=plus[j]*n,minus[j]*n
        eq=q(2)*(kappa*p*mm).sqrt()
        phi=eq.bessel_i(0)
        psi=1 if eq==0 else 2*eq.bessel_i(1)/eq
        A=maxq(ab[0],ab[1]);B=maxq(ab[2],ab[3])
        # Each k-derivative kernel is (k/2)*coordinate'*opposite_endpoint*phi0.
        # Differentiate this expression in v once, using the fundamental
        # theorem at the moving upper limit and phi0'=phi1.
        mixed=(k/2)*p*mm*phi*(A+B)
        md=(k/2)*( (ep*mm*A+em*p*B)*phi+
             (p*em*A+mm*ep*B)*phi+
             p*mm*(A+B)*psi*kappa*(ep*mm+p*em))
        # Same bound on the negative square with equal side lengths.
        en=k*mm;phin=en.bessel_i(0);psin=1 if en==0 else 2*en.bessel_i(1)/en
        last=k*mm*mm*phin*B
        ld=k*B*(2*em*mm*phin+mm**2*psin*kappa*2*em*mm)
        val.append(q("4.069e-10")+delta*maxq(mixed,last))
        slope.append(q("5.005e-5")+delta*maxq(md,ld))
        if os.environ.get("SCHIFFER_K_STAGE","0")=="2" or jet:
            # d_k²[kappa φ1(kappa b)] = .5 φ0(kappa b)+kappa b φ1(kappa b).
            # d_b thereof costs kappa*(1.5 φ1+|kappa b|·|φ1'|).
            l2=[];d2=[]
            for length1,length2,s1,s2 in [(p,mm,ep,em),(mm,mm,em,em)]:
                u=length1*length2; du=s1*length2+length1*s2
                bound=(2*(kappa*u).sqrt()).bessel_i(0)
                ax=max(ab)+delta*ray_jet
                lsec=2*ax*u*bound*(q(".5")+kappa*u)+2*k*ray_jet*u*bound
                ldsec=2*ax*bound*(2*du*(q(".5")+kappa*u)+u*kappa*du*(q("1.5")+kappa*u))
                ldsec+=2*k*ray_jet*bound*(2*du+u*kappa*du)
                assert lsec<q("1e9") and ldsec<q("1e11")
                l2.append(lsec);d2.append(ldsec)
                if second:
                    third=2*ax*u*(k/2)*u*(q("1.5")+kappa*u)*bound
                    third+=6*ray_jet*u*(q(".5")+kappa*u)*bound
                    td=2*ax*(k/2)*bound*(3*du*u*(q("1.5")+kappa*u)+u*u*kappa*du*(q("2.5")+kappa*u))
                    td+=6*ray_jet*bound*(2*du*(q(".5")+kappa*u)+u*kappa*du*(q("1.5")+kappa*u))
                    assert third<q("1e11") and td<q("1e13")
            nd=q("4.069e-10")+delta*(q(".000002") if jet else 3615)+delta**2*q("1e9")/2
            ns=q("5.005e-5")+delta*(q(".175") if jet else 36045)+delta**2*q("1e11")/2
            if second:
                nd=q("4.069e-10")+delta*q(".000002")+delta**2*minq(max(l2),q(8146))/2+delta**3*q("1e11")/6
                ns=q("5.005e-5")+delta*q(".175")+delta**2*minq(max(d2),q("7.185e8"))/2+delta**3*q("1e13")/6
            val[-1]=nd if jet else minq(val[-1],nd)
            slope[-1]=ns if jet else minq(slope[-1],ns)
    variation=[]
    for i in range(n):
        v=sum(plus[j]*((k/2)*(lp[i+1]-lp[j])).cosh() for j in range(i+1))
        variation.append((plus[i]*(grad+kappa*(f0+grad*lp[i+1])*v)+aerr/n).upper())
    av=acc(variation);counts=[q(0)]*n;axes=[q(0)]
    for j in range(n):
        cs=[kappa*minus[j]*x for x in plus]
        old=acc([kappa*plus[i]*counts[i] for i in range(n)])
        budget=[]
        for i in range(n):
            l,r=min(i,j),max(i,j)+1
            budget.append(av[r]-av[l]+old[r]-old[l]+val[j])
        cell=[q(0)]*n
        assert max(cs)<1
        cell[j]=(budget[j]/(1-cs[j])).upper()
        for ix in (range(j-1,-1,-1),range(j+1,n)):
            pre=cs[j]*cell[j]
            for i in ix:
                cell[i]=((budget[i]+pre)/(1-cs[i])).upper()
                pre+=cs[i]*cell[i]
        for i in range(n): counts[i]=(counts[i]+minus[j]*cell[i]).upper()
        axes.append(maxq(axes[-1],cell[0]))
    dtip=2*(n*variation[-1]+slope[-1]+kappa*n*plus[-1]*counts[-1])+slope[-1]+delta*terminal_jet
    counts=[q(0)]*n;final=[]
    for j in range(n):
        cs=[kappa*minus[j]*v for v in minus];assert max(cs)<1
        prev=acc([kappa*minus[i]*counts[i] for i in range(n)])
        pre=q(0)
        for i in range(n):
            z=((axes[i+1]+axes[j+1]+prev[i+1]+pre)/(1-cs[i])).upper()
            pre+=cs[i]*z
            counts[i]=(counts[i]+minus[j]*z).upper()
            if i==j: final.append((z+val[j]).upper())
    first=2*(n*variation[0]+slope[0])/(1-kappa*minus[0]*plus[0])/(1-kappa*minus[0]**2)+slope[0]
    # Comparing against the larger old budgets leaves the old angular test intact.
    # Reuse exactly the native reserve of the original continuous cover.
    fixed.grad=q(".0001")
    baseline,oldtip=fixed.physical_errors()
    ratios=[];added=[]
    for j in range(len(baseline)):
        i=j*n//len(baseline)
        now=(first if i==0 else final[i]*len(baseline)/j)+delta*(qcost[j] if second else quotient_jet)
        # Old routine rounded the interval up with 1e-10, as used in cover.
        ratios.append((now/q(float(baseline[j]))).upper())
        added.append((now-q(float(baseline[j]))).upper())
    print("halfwidth, new wall residual and Euclidean gradient",delta,f0,grad)
    print("axis variation, mixed/last sup variation at tip, final slope error",aerr,val[-1],dtip)
    print("max fractions of accepted old quotient and terminal errors",max(ratios),dtip/q(oldtip))
    increase=maxq(max(added),dtip-q(oldtip))
    print("max absolute deterioration of proven minimum",increase)
    assert increase<q(".0003")


if __name__=="__main__":
    run(q(sys.argv[6]) if len(sys.argv)>6 else q("1e-15"))
