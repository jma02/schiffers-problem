"""Arb enclosure of the only negative pressure calibration for f=k=1, b=2."""
from fractions import Fraction
from pathlib import Path
import os
import sys

here = Path(__file__).resolve().parent
scratch = next(p for p in (here,*here.parents) if (p/"gaussian-beam-nested-ovals.py").is_file())
sys.path.insert(0,os.environ.get("SCHIFFER_FLINT",str(scratch.parent/".publication/beam-validation-deps")))
from flint import arb, ctx

ctx.prec = 144
raw = ["1","-.10749958639830441",".0018258706979592434","-.000013116471037528003",
       ".000000052184364928243452","-.00000000013196864381981998",
       ".00000000000023092340113128382","-.00000000000000029623807181419106"]
leg = [Fraction(0)]*(2*len(raw)-1)
leg[::2] = list(map(Fraction,raw))
lam = Fraction(".31900005514689234")


def times_x(values):
    result = [Fraction(0)]*(len(values)+1)
    for n,v in enumerate(values):
        result[n+1] += v*Fraction(n+1,2*n+1)
        if n:
            result[n-1] += v*Fraction(n,2*n+1)
    return result


residual = times_x(times_x(leg))
for n,v in enumerate(leg):
    residual[n] += (n*(n+1)-lam)*v
assert sum(map(abs,residual)) < Fraction(1,10**14)
assert sum(map(abs,leg[1:])) < Fraction(11,100)


def to_arb(q):
    return arb(q.numerator)/q.denominator


def power_coefficients():
    prev,pol = [],[Fraction(1)]
    p = [Fraction(0)]*len(leg)
    for n,scale in enumerate(leg):
        for i,v in enumerate(pol):
            p[i] += scale*v
        nxt = [Fraction(0)]+[v*Fraction(2*n+1,n+1) for v in pol]
        for i,v in enumerate(prev):
            nxt[i] -= v*Fraction(n,n+1)
        prev,pol = pol,nxt
    return list(map(to_arb,p[::2]))


coeffs = power_coefficients()
uncertainty = arb(0,arb("3e-14"))


def angular(x):
    s = x*x
    val = arb(0)
    for coeff in reversed(coeffs):
        val = s*val+coeff
    return val+uncertainty


def certify(N=16384):
    J = arb(0)
    layer = arb(0)
    denom = angular(arb(1))
    for j in range(N):
        x = arb(2*j+1,1)/(2*N)
        J += (arb(5).sqrt()*x).cos()*angular(x)
        u = arb(2).sqrt()*x
        length = (8+u*u).sqrt()
        layer += (u*length).cos()*angular(1-u*u)/length
    J /= N*denom
    layer *= arb(2).sqrt()/(N*denom)
    weight = layer/(J*J)
    print("J",J.str(12),"cosine layer",layer.str(12),"weight",weight.str(12))
    assert J>0 and layer<0
    assert weight > arb("-.552") and weight < arb("-.550")
    return weight


if __name__ == "__main__":
    certify()
    waist = arb(2)
    cylinder_weight = waist.bessel_y(0)/waist.bessel_j(0)
    assert arb("2.27957") < cylinder_weight < arb("2.27958")
    assert waist.bessel_j(0)>0 and waist.bessel_y(1)<arb("-.107")
    print("cylinder monopole ratio at kb=2",cylinder_weight.str(14))
