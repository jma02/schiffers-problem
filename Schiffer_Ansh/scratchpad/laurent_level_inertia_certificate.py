"""Certified Dirichlet shell index on the asymmetric Laurent oval.

The decimal log widths in the companion text file are proposed checkpoints.
Arb certifies the full continuum operator independently at each checkpoint.
Pass a directory containing python-flint as the first argument, optionally
followed by a start and exclusive end checkpoint index.
"""

from pathlib import Path
import sys
if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])
from flint import acb, acb_mat, arb, ctx


pi = arb.pi()
terms = {1: acb(2)}
for i, (a, ph) in enumerate([(".32",".22"),(".16",".85"),(".045","-.41")], 1):
    terms[-i] = -i*arb(a)*acb(0,arb(ph)).exp()


def adjoint(a):
    return a.conjugate().transpose()


def moment(L, nr, s):
    if s == 0:
        return acb_mat([[int(i==j) for j in range(nr)] for i in range(nr)])
    decay = (-s*L).exp()
    cosine = [s*L*(1-(-1)**j*decay)/((s*L)**2+(j*pi)**2) for j in range(2*nr+1)]
    return acb_mat([[cosine[abs(i-j)]-cosine[i+j+2] for j in range(nr)] for i in range(nr)])


def negative_index(block):
    # All roots are real. Descartes' rule on P(-x) is therefore exact,
    # provided the zero eigenvalue and ambiguous coefficient signs are absent.
    poly = block.charpoly()
    signs = []
    for n, c in enumerate(poly):
        value = (-1)**n*c.real
        if value > 0:
            signs.append(1)
        elif value < 0:
            signs.append(-1)
        elif value == 0 and n:
            continue
        else:
            raise ArithmeticError("uncertified block characteristic coefficient")
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def certified_indices(width, nr, half, sides=(False,True)):
    L = arb(width)
    zeros = acb_mat(nr,nr)
    powers = {s:moment(L,nr,s) for s in range(-12,5)}
    components=[(d-e,d+e,256*a*b.conjugate()) for d,a in terms.items() for e,b in terms.items()]
    bands = {}
    square = {}
    for d,s,v in components:
        bands[d] = bands.get(d,zeros)+powers[s]*v
        for e,t,w in components:
            square[d+e] = square.get(d+e,zeros)+powers[s+t]*(v*w)
    # Mixed angular/radial high-frequency subspace is coercive.
    max0=sum(map(abs,terms.values()))
    maxL=sum(abs(v)*(-d*L).exp() for d,v in terms.items())
    vcap=256*max(max0.upper(),maxL.upper())**2
    gap=min(arb(half**2),((nr+1)*pi/L)**2)-vcap
    assert gap>0
    all_tail={}
    products={(e,d):a*b for e,a in bands.items() for d,b in bands.items()}
    for d in square:
        all_tail[d]=square[d]-sum((h for (e,j),h in products.items() if e+j==d),zeros)
    # Off-diagonal absolute row sums majorize the PSD loss by a diagonal form.
    penalty={}
    cache={}
    for a in range(-half,half):
        key=(min(8,a+half),min(8,half-1-a))
        if key not in cache:
            losses=[arb(0) for _ in range(nr)]
            for b in range(max(-half,a-8),min(half,a+9)):
                d=a-b
                value=all_tail[d]
                for e in bands:
                    if not -half<=a-e<half and (e,d-e) in products:
                        value=value+products[e,d-e]
                for l in range(nr):
                    losses[l]+=sum(abs(value[l,j]) for j in range(nr))
            cache[key]=[(s/gap).upper() for s in losses]
        penalty[a]=cache[key]
    size=4*nr
    diag=acb_mat([[-bands.get(i//nr-j//nr,zeros)[i%nr,j%nr] for j in range(size)]
                  for i in range(size)])
    sub=acb_mat([[-bands.get(4+i//nr-j//nr,zeros)[i%nr,j%nr] for j in range(size)]
                 for i in range(size)])
    substar=adjoint(sub)
    kinetic=[((l+1)*pi/L)**2 for l in range(nr)]
    counts=[]
    for lower in sides:
        previous=None
        count=0
        for first in range(-half,half,4):
            block=acb_mat(diag)
            for i in range(size):
                n=first+i//nr
                block[i,i]+=kinetic[i%nr]+n*n-(penalty[n][i%nr] if lower else 0)
            if previous is not None:
                block-=sub*previous.solve(substar)
            count+=negative_index(block)
            previous=block
        counts.append(count)
    return counts


if __name__=="__main__":
    widths=Path(__file__).with_name("laurent_level_widths.txt").read_text().splitlines()
    begin=int(sys.argv[2]) if len(sys.argv)>2 else 0
    end=int(sys.argv[3]) if len(sys.argv)>3 else len(widths)
    offset_text=sys.argv[4] if len(sys.argv)>4 else "0"
    for i in range(begin,end):
        nr=12 if i in (76,95,127) else 8
        half=128 if i in (95,127) else 64
        for precision in (256,512,1024,2048):
            ctx.prec=precision
            offset=arb(offset_text)
            # The common constants also need the current accuracy.
            pi=arb.pi()
            for j,(a,ph) in enumerate([(".32",".22"),(".16",".85"),(".045","-.41")],1):
                terms[-j]=-j*arb(a)*acb(0,arb(ph)).exp()
            try:
                if offset:
                    ell=arb(widths[i])
                    answer=(certified_indices(ell-offset,nr,half,(False,))
                            +certified_indices(ell+offset,nr,half,(True,)))
                else:
                    answer=certified_indices(widths[i],nr,half)
                break
            except (ArithmeticError,ZeroDivisionError):
                if precision==2048:
                    raise
        print(i,widths[i],answer,precision,"half-window",float(offset),flush=True)
        assert answer==[i,i]
