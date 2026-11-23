"""First wavenumber derivative of the frozen-source boundary discrepancy."""
from pathlib import Path
import importlib.util
import os
import numpy as np
from cubic_incidence_transfer_certificate import q,acb,acb_mat,dy,PI,I,model,modes,L,sourcefile

file=next(p/"cubic-incidence-modal-residual.py" for p in (
    sourcefile.parent,Path(__file__).resolve().parent) if (p/"cubic-incidence-modal-residual.py").is_file())
spec=importlib.util.spec_from_file_location("cubic_native",file)
native=importlib.util.module_from_spec(spec);spec.loader.exec_module(native)


def run():
    n=2048
    sources=list(map(dy,model["sources"]))
    coeff=acb_mat([[dy(a) for a in row] for row in model["coefficients"]])
    strength=sum(abs(dy(a)) for a in model["coefficients"].flat)
    # At |x−center|≤.063 the derivative Taylor remainder follows from
    # |a_j|≤3·2^j on the same radius-1/2 circle as the native check.
    degree=28
    k0table=native.table(degree)
    table=[p.derivative() for p in k0table]
    ratio=q(".126")
    kernel_tail=6*(degree+1)*ratio**degree/(1-ratio)**2
    samples=[[] for l in modes]
    step=os.environ.get("SCHIFFER_K_STAGE","")
    second=step=="jet2"
    jet=step in ("jet","jet2")
    extra_strength=q(0)
    if jet:
        data=np.load(Path(__file__).with_name("cubic_frequency_jet.npz"))
        dk=acb_mat([[dy(z) for z in row] for row in data["sources_k"]])
        extra_strength=sum(abs(dy(z)) for z in data["sources_k"].flat)
    for start in range(0,n,32):
        points=[native.point((2*PI*I*j/n).exp()) for j in range(start,start+32)]
        mat=[];fmat=[]
        for z in points:
            row=[];frow=[]
            for y in sources:
                r=abs(z-y);w=16*r;idx=round(float((8*w).mid()))
                d=w-q(idx)/8
                assert abs(d)<q(".063") and 16<=idx<=640 and r<5
                Fp=table[idx-16](d)
                if second:
                    F=k0table[idx-16](d)
                    row.append(-r*r*(F+Fp/w))
                    frow.append(2*r*Fp)
                else:
                    row.append(r*Fp)
                    if jet: frow.append(k0table[idx-16](d))
            mat.append(row)
            if jet: fmat.append(frow)
        out=acb_mat(mat)*coeff
        if jet: out+=acb_mat(fmat)*dk
        for i,z in enumerate(points):
            vals=native.incident_modes(z,L+(2 if second else 1))
            for h,l in enumerate(modes):
                inc=(-(z*z*vals[h]+2*abs(z)**2*vals[h+2]+z.conjugate()**2*vals[h+4])/4
                     if second else (I/2)*(z*vals[h]+z.conjugate()*vals[h+2]))
                samples[h].append(inc-out[i,h])
    # Summed analytic strip norm of modal derivative discrepancies: Hankel
    # term <=8e4 by wall strip proof. For incoming modes, shift illumination
    # by .1, then use |z−conj(z#)|<=.178 and |z#|<2.62.
    M=q("2e6")+3*extra_strength
    if second: M=q("2e8")
    incident=3*q(".1").exp()*(8*(q(".178")*q(".1").exp()+2*q("2.62")*q(".1").sinh())).exp()
    assert 2*incident/(1-(-q(".1")).exp())+q("8e4")<M
    rho=(-q(1)/32).exp();mid=n//2
    # DFT of the pointwise summed matrix truncation error costs the same
    # per mode sum at every Fourier index.
    terr=3*ratio**(degree+1)/(1-ratio)
    err=(25*strength*(terr+kernel_tail/2)+10*extra_strength*kernel_tail if second
         else 5*strength*kernel_tail+extra_strength*terr)
    sumk=[err for j in range(n)]
    spectra=[]
    for line in samples:
        spec=acb.dft(line)
        for j,z in enumerate(spec): sumk[j]+=abs(z)/n
        if second: spectra.append([x/n for x in spec])
    # Unresolved incident orders l>L, using its two incident neighbors.
    r=q(8)*q("2.62")
    tail=2*q("2.62")*r**L/q.fac_ui(L)*(r*r/(L+1)).exp()/(1-r/(L+1))
    if second:
        tail=2*q("2.62")**2*r**(L-1)/q.fac_ui(L-1)*(r*r/L).exp()/(1-r/L)
    sup=[];rms=[]
    for j in range(3):
        high=4*M*mid**j*rho**mid/(1-rho*(1+q(1)/mid)**j)
        high+=tail*[1,32,2048][j]
        terms=[min(i,n-i)**j*s for i,s in enumerate(sumk)]
        sup.append(sum(terms)+high)
        rms.append(sum(s*s for s in terms).sqrt()+high)
    if second:
        # Nonnegative norms are bounded on the continuous illumination
        # circle using linear interpolation/Bernstein on the Banach-valued
        # Fourier polynomial. Both tails and tabulation errors are outside.
        nodes=512
        sums=[[q(0)]*nodes for _ in range(3)]
        squares=[[q(0)]*nodes for _ in range(2)]
        tailgrid=[q(0)]*3
        for i in range(n):
            freq=min(i,n-i)
            if freq>512:
                for j in range(3):tailgrid[j]+=freq**j*sumk[i]
                continue
            row=[acb(0)]*nodes
            for idx,l in enumerate(modes):row[int(l)%nodes]=spectra[idx][i]
            for loc,z in enumerate(acb.dft(row)):
                t=abs(z).upper()
                for j in range(3):sums[j][loc]+=freq**j*t
                for j in range(2):squares[j][loc]+=(freq**j*t)**2
            for j in range(3):tailgrid[j]+=freq**j*err
        factor=1-(PI*L/nodes)**2/2
        for j in range(3):
            high=4*M*mid**j*rho**mid/(1-rho*(1+q(1)/mid)**j)+tail*[1,32,2048][j]
            sup[j]=max(s.upper() for s in sums[j])/factor+high+tailgrid[j]
            if j<2: rms[j]=max(s.upper() for s in squares[j]).sqrt()/factor+high+tailgrid[j]
    print("Frequency residual derivative order",2 if second else 1,
          "wall F0,F1,F2 and R0,R1",*[z.upper() for z in sup+rms[:2]])
    if second:
        assert sup[0]<17100 and sup[1]<272000 and sup[2]<q("5.95e6") and rms[0]<2270 and rms[1]<37300
    elif jet:
        assert sup[0]<q(".000005") and sup[1]<q(".005") and sup[2]<q("5.2")
        assert rms[0]<q(".000005") and rms[1]<q(".005")
    else:
        assert sup[0]<481 and sup[1]<7900 and sup[2]<178000
        assert rms[0]<60 and rms[1]<1010


if __name__=="__main__":
    run()
