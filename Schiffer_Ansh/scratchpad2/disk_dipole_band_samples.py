"""Disk conormal signs from direct interval Bessel ranges on 64 frequency boxes."""
from flint import acb, arb, ctx


def sign_runs(values, rotation, error):
    # Keep the strongest sample in each sign run; the proof verifies it again.
    runs=[]
    for j,value in enumerate(values):
        v=(rotation*value).real
        s=1 if v>error else -1 if v< -error else 0
        if s==0:
            continue
        strength=float((s*v-error).lower())
        if runs and runs[-1][0]==s:
            if strength>runs[-1][1]:
                runs[-1]=(s,strength,j)
        else:
            runs.append((s,strength,j))
    assert all(s*(rotation*values[j]).real>error for s,_,j in runs)
    return runs


def verify():
    ctx.prec=160
    left,right=arb(701558)/100000,arb(701559)/100000
    cut=36
    gain=2*cut/right-1
    assert gain>1
    powers=[acb(1),acb(0,1),acb(-1),acb(0,-1)]
    coeff=None; tail=arb(0)
    for i in range(64):
        lo=left+i*(right-left)/64; hi=left+(i+1)*(right-left)/64
        band=lo.union(hi)
        h=[acb(band.bessel_j(n),band.bessel_y(n)) for n in range(cut+1)]
        assert h[-1].imag<h[-2].imag<0
        tail=tail.max(2/abs(h[-1].imag)/(1-1/gain))
        cc=[(2 if n else 1)*powers[n%4]/h[n] for n in range(cut)]
        if coeff is None:
            coeff=cc
        else:
            coeff=[acb(u.real.union(v.real),u.imag.union(v.imag)) for u,v in zip(coeff,cc)]
    values=[sum(c*(n*arb.pi()*j/360).cos() for n,c in enumerate(coeff))
            for j in range(361)]
    counts=[]
    for p in range(64):
        phase=(p*arb.pi()/64).union((p+1)*arb.pi()/64)
        rot=acb(0,phase).exp()
        counts.append(len(sign_runs(values,rot,tail))-1)
    assert min(counts)>=6
    # One single, fixed phase and ordered sample list across the whole band.
    phase=arb.pi()/32; rot=acb(0,phase).exp()
    runs=sign_runs(values,rot,tail)
    assert len(runs)>=8
    floor=arb(1)/100
    witness=[(-1,0),(1,31),(-1,69),(1,109),(-1,150),(1,193),(-1,242),(1,320)]
    assert all(s*(rot*values[j]).real>tail+floor for s,j in witness)
    tlo=arb('7.0155866698156187534'); thi=arb('7.0155866698156187537')
    assert tlo.bessel_j(1)<0<thi.bessel_j(1)
    assert left<tlo-arb(3)/10**6 and thi+arb(3)/10**6<right
    print('Exact band [7.01558,7.01559], symmetric subband |kR-j_(1,2)| <= 3e-6.')
    print('Direct whole-band inverse Hankel tail <=',tail.upper().str(6))
    print('Minimum half-wall changes on 64 closed projective phase boxes:',min(counts))
    print('Fixed phase pi/32, signed theta indices (theta=j*pi/360):',
          witness,'uniform margin > .01')


if __name__=='__main__':
    verify()
