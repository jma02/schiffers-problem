"""Certified occupied balls for buried star-shaped soft candidates of the unit sphere."""

from pathlib import Path
import math
import sys

for directory in Path(__file__).resolve().parents:
    deps = directory / ".publication" / "beam-validation-deps"
    if deps.is_dir():
        sys.path.insert(0, str(deps))
        break
from flint import acb, arb, ctx


ctx.prec = 450
def spherical_h(x, last):
    j = [(arb.pi()/(2*x)).sqrt()*x.bessel_j(arb(l)+arb(1)/2) for l in range(last+1)]
    y = [-x.cos()/x, -x.cos()/x**2-x.sin()/x]
    for l in range(1, last):
        y.append((2*l+1)*y[l]/x-y[l-1])
    return [acb(jl, yl) for jl, yl in zip(j, y)]


def lower_modulus(k, r, target, last=90):
    anchor, small = spherical_h(k, last), spherical_h(k*r, last)
    coeff = [(acb(0,1)**l)*(2*l+1)*(small[l].real-anchor[l].real*small[l]/anchor[l])
             for l in range(last+1)]
    next_l = last + 1
    assert k < (2*next_l+1)*r
    tail = (2/r*(k/r)**next_l/math.prod(range(1, 2*next_l, 2))
            / (1-k/((2*next_l+1)*r)))
    # Shifted l-th Legendre polynomial has Bernstein control points
    # (-1)^(l-i) binom(l,i). Elevate each one to the common degree.
    control = []
    for j in range(last+1):
        value = acb(0)
        for l, c in enumerate(coeff):
            factor = sum((-1)**(l-i)*math.comb(l,i)**2*math.comb(last-l,j-i)
                         for i in range(max(0,j+l-last), min(j,l)+1))
            value += c*factor
        control.append(value/math.comb(last,j))

    def certify(row, depth):
        value = row[0]
        direction = value.conjugate()/abs(value) if abs(value)>0 else acb(1)
        lower = min((z*direction).real.lower() for z in row)-tail
        if lower > target or abs(value)+tail < target or depth>=18:
            return lower
        # de Casteljau bisection restricts one Bernstein curve to its two halves.
        left, right = [row[0]], [row[-1]]
        while len(row)>1:
            row = [(x+y)/2 for x,y in zip(row,row[1:])]
            left.append(row[0])
            right.append(row[-1])
        return min(certify(left,depth+1), certify(right[::-1],depth+1))
    return certify(control, 0)


def benchmark(k, radius):
    k, r = arb(k), arb(radius)
    anchor = spherical_h(k, 62)
    pressure_series = sum((2*l+1)/abs(h)**2 for l,h in enumerate(anchor))
    first = len(anchor)
    term = (2*first+1)*k**(2*first+2)/math.prod(range(1,2*first,2))**2
    ratio = (2*first+3)*k**2/(2*first+1)**3
    assert ratio < 1
    pressure = (4*arb.pi()/k**2)*(pressure_series+term/(1-ratio))
    cutoff = (pressure/k**2 * (arb(1).exp()*k**2/(6*arb.pi()))**(arb(3)/2)).sqrt()
    lower = lower_modulus(k, r, cutoff+arb(".0001"))
    print("k, radius, modulus lower, upper cutoff, excess", float(k), float(r),
          float(lower.lower()), float(cutoff.upper()), float((lower-cutoff).lower()), flush=True)
    return lower>cutoff


def flux_upper(k, radius, cutoff_l):
    """Certify the empty-core DtN difference when all omitted j_l are positive."""
    k, r = arb(k), arb(radius)
    assert cutoff_l*(cutoff_l+1)>=k**2
    assert k*r < arb.pi()
    h_outer, h_inner = spherical_h(k, cutoff_l), spherical_h(k*r, cutoff_l)
    upper = arb(0)
    for l in range(cutoff_l):
        h, g = h_outer[l], h_inner[l]
        upper += (2*l+1)*h.real/abs(h)**2 * (h.real*g.imag/g.real - h.imag)
    upper *= 4*arb.pi()/k
    print("finite upper bound on inner DtN difference", float(upper.upper()), flush=True)
    return upper<0


if __name__ == "__main__":
    if len(sys.argv)>1:
        for radius in sys.argv[2:]:
            benchmark(sys.argv[1], radius)
    else:
        assert benchmark("1", ".43")
        assert benchmark("5", ".37")
        assert benchmark("8", ".30")
        assert flux_upper("5", ".37", 6)
