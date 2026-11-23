"""Numerical reconnaissance for Dirichlet double levels of the finite Laurent oval."""

from math import pi, exp, log
import numpy as np


terms = {1: 2, -1: -.32*np.exp(.22j), -2: -.32*np.exp(.85j),
         -3: -.135*np.exp(-.41j)}


def radial_moment(width, nrad, scale):
    ll = np.arange(1, nrad+1)
    if scale == 0:
        return np.eye(nrad)
    def cosine(n):
        return (scale/width)*(1-(-1.)**n*exp(-scale*width))/(scale**2+(pi*n/width)**2)
    return cosine(ll[:,None]-ll)-cosine(ll[:,None]+ll)


def count(width, nrad=8, groups=28):
    bands = {delta:np.zeros((nrad,nrad),complex) for delta in range(-4,5)}
    for j, aj in terms.items():
        for m, am in terms.items():
            bands[j-m] -= 256*aj*np.conjugate(am)*radial_moment(width,nrad,j+m)
    zero = np.zeros_like(bands[0])
    diagonal = np.block([[bands.get(i-j,zero) for j in range(4)] for i in range(4)])
    sub = np.block([[bands.get(4+i-j,zero) for j in range(4)] for i in range(4)])
    modes = np.arange(-2*groups,2*groups)
    radial = (pi*np.arange(1,nrad+1)/width)**2
    correction = 0
    number = 0
    for m in modes.reshape(groups,4):
        block = diagonal+np.diag((m[:,None]**2+radial).ravel())-correction
        block = (block+block.conj().T)/2
        number += np.count_nonzero(np.linalg.eigvalsh(block)<0)
        correction = sub@np.linalg.solve(block,sub.conj().T)
    return number


def sample(nrad,groups):
    # Coxing intervals that enclose one level need no fine discretization.
    lo,hi=.035,.39
    data={lo:count(lo,nrad,groups),hi:count(hi,nrad,groups)}
    def separate(a,b):
        if data[b]-data[a]<2:
            return
        mid=(a+b)/2
        data[mid]=count(mid,nrad,groups)
        if mid==a or mid==b:
            raise RuntimeError((a,b,data[a],data[b]))
        separate(a,mid)
        separate(mid,b)
    separate(lo,hi)
    intervals=[(a,b,data[b]) for a,b in zip(sorted(data),sorted(data)[1:]) if data[b]>data[a]]
    return data,intervals


def bracket(width, nrad=8, half=64, shift=0, diagonal_tail=False):
    """Galerkin and tail-Schur negative index, before round-off validation."""
    l = np.arange(1,nrad+1)
    zero = np.zeros((nrad,nrad),complex)
    powers = {a:radial_moment(width,nrad,a) for a in range(-12,5)}
    components = [(a-b,a+b,256*v*np.conjugate(w))
                  for a,v in terms.items() for b,w in terms.items()]
    bands = {}
    squares = {}
    for d,s,v in components:
        bands[d]=bands.get(d,zero)+v*powers[s]
        for e,t,w in components:
            squares[d+e]=squares.get(d+e,zero)+v*w*powers[s+t]
    maxv = 256*max(sum(abs(v)*np.exp(-d*x) for d,v in terms.items())
                   for x in (0,width))**2
    gap = min(half**2,((nrad+1)*pi/width)**2)-maxv
    assert gap>0
    # Precompute the part independent of angular truncation.
    tail = {}
    for d,v in squares.items():
        tail[d]=v-sum((bands[e]@bands[d-e] for e in bands if d-e in bands),start=zero)
    diag_error={}
    if diagonal_tail:
        for a in range(-half,half):
            penalty=np.zeros(nrad)
            for b in range(max(-half,a-8),min(half,a+9)):
                d=a-b
                extra=tail.get(d,zero)
                if min(a+half,half-1-a)<4:
                    for e,h in bands.items():
                        if not -half<=a-e<half and d-e in bands:
                            extra=extra+h@bands[d-e]
                penalty+=np.sum(np.abs(extra),axis=1)
            diag_error[a]=np.diag(penalty/gap)
    def blocks(lower):
        # residual correction = Q-angle term + residual of radial projection.
        def off(a,b):
            d=a-b
            if abs(d)>8:
                return zero
            value=-bands.get(d,zero)
            if lower and diagonal_tail:
                return value-diag_error[a] if a==b else value
            if lower:
                extra=tail.get(d,zero)
                if min(a+half,half-1-a)<4:
                    for e,h in bands.items():
                        if not -half<=a-e<half and d-e in bands:
                            extra=extra+h@bands[d-e]
                value=value-extra/gap
            return value
        size=4 if diagonal_tail else 8
        ma=np.arange(-half,half).reshape(-1,size)
        last=None
        number=0
        for gr in ma:
            diag=np.block([[off(a,b) for b in gr] for a in gr])
            diag+=np.diag((gr[:,None]**2+(pi*l/width)**2+shift).ravel())
            if last is not None:
                sub=np.block([[off(a,b) for b in gr-size] for a in gr])
                diag-=sub@np.linalg.solve(last,sub.conj().T)
            last=(diag+diag.conj().T)/2
            number+=np.count_nonzero(np.linalg.eigvalsh(last)<0)
        return int(number)
    return blocks(False),blocks(True)


if __name__=="__main__":
    import sys
    nr,ng=(int(x) for x in sys.argv[1:3]) if len(sys.argv)>2 else (8,28)
    data,intervals=sample(nr,ng)
    print("crossings",len(intervals),"checkpoints",len(data),"min checkpoint gap",
          min(b-a for a,b,_ in intervals))
    for a,b,i in intervals:
        print(f"{i:2} {a:.13g}, {b:.13g}")
