"""Certified uniform smooth wall residual of frozen angular-mode MFS data."""

import hashlib
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
for p in (HERE, *HERE.parents):
    bundled = p/".publication"/"beam-validation-deps"
    if bundled.is_dir():
        sys.path.insert(0,str(bundled))
        break
from flint import acb, acb_mat, acb_poly, arb, ctx

ctx.prec = 144
pi, iunit = arb.pi(), acb(0,1)
terms = [arb(a)*(iunit*arb(b)).exp() for a,b in
         [(".32",".22"),(".16",".85"),(".045","-.41")]]


def point(t):
    return 2*t+sum(a*t.conjugate()**j for j,a in enumerate(terms,1))


def fundamental(center, degree):
    v = [acb(-center.bessel_y(0),center.bessel_j(0))/4,
         acb(center.bessel_y(1),-center.bessel_j(1))/4]
    for j in range(degree-1):
        old = v[j-1] if j else 0
        v.append(-((j+1)**2*v[j+1]+center*v[j]+old)/(center*(j+2)*(j+1)))
    return acb_poly(v)


def table(degree):
    # Y_0 and Y_1 near the direct/asymptotic algorithm transition can lose
    # over a hundred bits. Freeze high-accuracy centers before matrix work.
    with ctx.workprec(336):
        values=[fundamental(arb(j)/8,degree) for j in range(16,641)]
    assert max(max(float(z.real.rad())+float(z.imag.rad()) for z in p.coeffs())
               for p in values)<1e-40
    return values


def incident_modes(z, limit):
    r = 16*abs(z)
    # Descending regular Bessel recurrence. Naive balls would lose
    # cancellation at low orders, so periodically restart from direct values.
    js = [None]*(limit+2)
    for top in range(limit, -1, -12):
        js[top], js[top+1] = r.bessel_j(top), r.bessel_j(top+1)
        for n in range(top, max(top-12,0),-1):
            js[n-1] = 2*n*js[n]/r-js[n+1]
    phases = [acb(1)]
    for n in range(limit):
        phases.append(phases[-1]*(z/abs(z)))
    return [iunit**(abs(l)%4)*js[abs(l)]*
            (phases[l] if l>=0 else phases[-l].conjugate())
            for l in range(-limit,limit+1)]


def physical_bound(f0,f1,f2):
    m, M, rad, h0 = map(arb,("1.225","2.775","2.53","1.50"))
    guard = arb(4)
    length = 2*pi*M
    B = (length/h0).sqrt()*(rad*f1/m+(arb(".5")+16*rad)*f0)
    C = length*rad*(f1/m)**2
    P = B+(B**2+C).sqrt()
    pressure_sup = 36*(f2+arb("2.8")*f1)+580*f0+41*P
    measuring = 2*(length/h0).sqrt()*P+20*length*f0
    energy = (C+(length/h0)*(rad*f1/m+(arb(".5")+16*guard)*f0)**2).sqrt()
    return arb(2).sqrt()*((pressure_sup+f1/m).max(measuring)+16**2*guard*energy/(2*pi).sqrt())


def physical_rms_bound(sup,rms):
    f0,f1,f2=sup
    r0,r1=rms
    m,M,r,h=map(arb,("1.225","2.775","2.53","1.50"))
    length=2*pi*M
    B=(length/h).sqrt()*(r*r1/m+(arb(".5")+16*r)*r0)
    C=length*r*(r1/m)**2
    pressure=B+(B**2+C).sqrt()
    split=arb(1)/128
    kernel=arb("8.3")*pi/(8*m)
    hypersingular=2*kernel*(split*f2+2*f1*(pi/split).log()+pi*arb("3.365")/m*f1)+290*f0
    wall=2*hypersingular+41*pressure+f1/m
    measuring=2*(length/h).sqrt()*pressure+20*length*r0
    energy=(C+(length/h)*(r*r1/m+(arb(".5")+64)*r0)**2).sqrt()
    return arb(2).sqrt()*(wall.max(measuring)+1024*energy/(2*pi).sqrt())


def angular_arb_check(spectra,tail,extra):
    """Certify sup and RMS by transforming only the incidence variable."""
    cutoff, nodes=640,1024
    count=len(spectra[0])
    modes=len(spectra)//2
    linear=[[arb(0) for _ in range(nodes)] for j in range(3)]
    squares=[[arb(0) for _ in range(nodes)] for j in range(2)]
    unpaid=[tail[j]+extra[j] for j in range(3)]
    for index in range(count):
        n=min(index,count-index)
        if n>cutoff:
            total=sum(abs(col[index]).upper() for col in spectra)
            for j in range(3):
                unpaid[j]+=n**j*total
            continue
        row=[acb(0)]*nodes
        for l in range(-modes,modes+1):
            row[l%nodes]=spectra[l+modes][index]
        for a,value in enumerate(acb.dft(row)):
            term=abs(value).upper()
            linear[0][a]+=term
            squares[0][a]+=term**2
            linear[1][a]+=n*term
            squares[1][a]+=(n*term)**2
            linear[2][a]+=n*n*term
    packet=1-(pi*modes/nodes)**2/2
    sup=[max(x.upper() for x in row)/packet+unpaid[j] for j,row in enumerate(linear)]
    rms=[max(x.upper() for x in row).sqrt()/packet+unpaid[j] for j,row in enumerate(squares)]
    bound=physical_rms_bound(sup,rms)
    print("All-Arb angular grid sup, RMS:",*[float(x.upper()) for x in sup+rms],flush=True)
    print("All-Arb angular grid physical gradient:",bound.upper(),flush=True)
    return sup,bound


def run(filename, count=4096):
    digest=hashlib.sha256(filename.read_bytes()).hexdigest()
    original=digest=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
    if filename.name=="cubic-incidence-mfs448.npz":
        assert original
    print("Frozen trial SHA256", digest,flush=True)
    files = np.load(filename)
    sources = [acb(float(v.real),float(v.imag)) for v in files["sources"]]
    modes = files["modes"]
    limit = int(max(modes))
    assert np.array_equal(modes,np.arange(-limit,limit+1))
    ncols = len(modes)
    coefficients = acb_mat(len(sources),ncols,[
        acb(float(v.real),float(v.imag)) for v in files["coefficients"].ravel()])
    weights = [sum(abs(coefficients[j,l]) for j in range(len(sources))).upper()
               for l in range(ncols)]
    assert sum(weights)<15000
    for j,s in enumerate(sources):
        assert abs(s-arb(".9")*point((2*pi*iunit*j/len(sources)).exp()))<arb("1e-12")

    degree=36
    approx = table(degree)
    q=arb(".126")
    trunc=3*q**(degree+1)/(1-q)
    samples=[[] for _ in modes]
    start=time.monotonic()
    rows=32
    for k in range(0,count,rows):
        pts=[point((2*pi*iunit*j/count).exp()) for j in range(k,k+rows)]
        values=[]
        for p in pts:
            for s in sources:
                x = 16*abs(p-s)
                j = round(8*float(x.mid()))
                dx = x-arb(j)/8
                assert 16<=j<=640 and abs(dx)<arb(".063")
                values.append(approx[j-16](dx))
        mat=acb_mat(rows,len(sources),values)*coefficients
        for i,p in enumerate(pts):
            incident=incident_modes(p,limit)
            for l in range(ncols):
                v=incident[l]-mat[i,l]
                uncertainty=(weights[l]*trunc).upper()
                samples[l].append(v+acb(arb(0,uncertainty),arb(0,uncertainty)))
        if k%512==0:
            print("wall rows", k+rows, "seconds",round(time.monotonic()-start,2),flush=True)
    print("Starting wall DFT",flush=True)
    spectra=[[v/count for v in acb.dft(col)] for col in samples]
    rho=(-arb(1)/32).exp()
    half=count//2
    # The one-source strip bound (source separation and ODE) is below 3000.
    # The plane mode is the angular integral of a plane wave, bounded by 8.
    total_strip=8*ncols+3000*sum(weights)
    tail=[4*total_strip*half**j*rho**half/(1-rho*(1+arb(1)/half)**j) for j in range(3)]
    # Incidence orders |l|>limit have no source coefficients. On the wall
    # complex strip both characteristic coordinates have modulus < 2.62.
    # Herglotz Laurent power coefficients bound each omitted mode.
    v=arb("20.96")
    incident_tail=2*v**(limit+1)/arb.fac_ui(limit+1)*(v*v/(limit+2)).exp()/(1-v/(limit+2))
    extra=[incident_tail*arb.fac_ui(j)*32**j for j in range(3)]
    mode_norms=[]
    mode_rms=[]
    for col in spectra:
        spectrum=[abs(a).upper() for a in col]
        mode_norms.append([sum(min(j,count-j)**n*a for j,a in enumerate(spectrum))
                           for n in range(3)])
        mode_rms.append([sum((min(j,count-j)**n*a)**2 for j,a in enumerate(spectrum)).sqrt()
                         for n in range(2)])
    linear=[sum(norm[j] for norm in mode_norms)+tail[j]+extra[j] for j in range(3)]
    print("sum of per-mode wall derivative sup bounds",*[float(a.upper()) for a in linear],flush=True)
    print("summed uniform physical gradient",float(physical_bound(*linear).upper()),flush=True)
    rlinear=[sum(row[j] for row in mode_rms)+tail[j]+extra[j] for j in range(2)]
    simpler=physical_rms_bound(linear,rlinear)
    print("All-Arb mode-triangle physical gradient:",simpler.upper(),flush=True)
    if original and count==4096:
        assert linear[0]<arb("1.20e-10") and simpler<arb("8.75e-6")
        angular_sup,angular_gradient=angular_arb_check(spectra,tail,extra)
        assert angular_sup[0]<arb("4.59e-11") and angular_gradient<arb("3.01e-6")
    # A posteriori real-incidence cancellation. FFT centers below are advisory
    # until the verified absolute FFT error is added in the companion routine.
    np.savez_compressed(str(filename.with_suffix(""))+"-wall-spectrum.npz",
        center=np.array([[complex(v) for v in col] for col in spectra]),
        uncertainty=np.array([[float((v.real.rad()+v.imag.rad()).upper()) for v in col]
                              for col in spectra]),
        tail=np.array([float(a.upper()) for a in tail]),
        extra=np.array([float(a.upper()) for a in extra]))


if __name__=="__main__":
    filename=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"cubic-incidence-mfs448.npz"
    count=int(sys.argv[2]) if len(sys.argv)>2 else 4096
    run(filename,count)
