"""Directed checks of the limiting physical disk/sphere tube-radius recovery."""

from pathlib import Path
import sys

for parent in Path(__file__).resolve().parents:
    dependency = parent / ".publication" / "beam-validation-deps"
    if dependency.is_dir():
        sys.path.insert(0, str(dependency))
        break
from flint import arb, ctx

ctx.prec = 256


def phase_ratio(p, x, truncation=18):
    nu = arb(p)/2-1
    numerator = arb(0)
    denominator = arb(0)
    for ell in range(truncation):
        order = nu+ell
        weight = (1 if ell == 0 else 2) if p == 2 else 2*ell+1
        j, y = x.bessel_j(order), x.bessel_y(order)
        norm = j*j+y*y
        numerator += weight*j*y/norm
        denominator += weight*j*j/norm
    h = nu+truncation
    j0 = (x/2)**h/(h+1).gamma()
    y0, y1 = x.bessel_y(h), x.bessel_y(h+1)
    assert y1 < y0 < 0
    # Negative Y has increasing modulus by the order recurrence. Thus for
    # the two tested dimensions, successive multiplicity-weighted |J/Y|
    # bounds have ratio ≤ 2*x/[2(h+1)] < 1/2, also for their squared tails.
    assert 2*x/(2*(h+1)) < arb(".5")
    lead = j0/abs(y0)
    weight = 2 if p == 2 else 2*truncation+1
    numerator += arb(0, (2*weight*lead).upper())
    denominator += arb(0, (2*weight*lead**2).upper())
    return numerator/denominator


def check(p, x):
    ratio = phase_ratio(p,x)
    nu = arb(p)/2-1
    lo, hi = arb(0), x.upper()
    for _ in range(110):
        mid = (lo+hi)/2
        trial = mid.bessel_y(nu)/mid.bessel_j(nu)
        if trial < ratio:
            lo = mid
        elif trial > ratio:
            hi = mid
        else:
            break
    relative = arb((hi+lo)/2,((hi-lo)/2).upper())/x
    scale = x**2 * (x.log()**2 if p == 2 else 1)
    gap = (1-relative)/scale
    print(f"p={p}, x={float(x):g}", "radius fraction", relative.str(11),
          "scaled gap", gap.str(9))
    assert relative>0 and relative<1 and gap>0
    return gap


for dim in (2,3):
    for x in (".1",".01",".001","1e-6"):
        gap = check(dim,arb(x))
    assert abs(gap-1)<arb(".08")
