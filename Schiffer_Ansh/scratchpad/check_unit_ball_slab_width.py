"""Directed interval full-pose slab check for the 3D unit soft ball at k=1."""

import math
from pathlib import Path
import sys


here = Path(__file__).resolve().parent
for directory in (here, *here.parents):
    deps = directory / ".publication" / "beam-validation-deps"
    if deps.is_dir():
        sys.path.insert(0, str(deps))
        break
from flint import acb, arb, ctx


ctx.prec = 360
b = arb(sys.argv[1] if len(sys.argv)>1 else ".006")
cos_cutoff = arb(sys.argv[2] if len(sys.argv)>2 else ".61")
assert b > 0 and b < arb.pi()/2 and cos_cutoff > 0 and (cos_cutoff < 1 or cos_cutoff == 1)
last = 31
j = [arb(1).sin(), arb(1).sin() - arb(1).cos()]
y = [-arb(1).cos(), -arb(1).cos() - arb(1).sin()]
for l in range(1, last):
    j.append((2 * l + 1) * j[l] - j[l - 1])
    y.append((2 * l + 1) * y[l] - y[l - 1])
coefficients = [acb(0, 2*l+1) * j[l] / acb(j[l], y[l]) for l in range(last + 1)]
tail_real = 2 * arb(1) / math.factorial(last+1)**2 / (1-arb(1)/(last+2)**2)
forward = sum(coefficients) + acb(arb(0, tail_real), arb(0, tail_real))
power = 4*arb.pi()*forward.imag
phase = -forward.real/forward.imag
moment = 8*arb.pi()*sum((l+1)*(coefficients[l]*coefficients[l+1].conjugate()).real
                         / ((2*l+1)*(2*l+3)) for l in range(last))
moment_lower = moment.lower() - 4*arb.pi()*tail_real*(2*sum(map(abs, coefficients))+tail_real)
p_away = (moment_lower*cos_cutoff/(2*power))**2
away_violation = p_away - phase*b.tan() - (1-p_away)*b.tan()**2
assert cos_cutoff==1 or away_violation > 0


def interval(lo, hi):
    return arb((lo+hi)/2, (hi-lo)/2)


def angular_column(z, tail):
    # Evaluate a polynomial with certified complex coefficient intervals.
    result = acb(0)
    for value in reversed(monomial_coeffs):
        result = result*z+value
    return result + acb(arb(0, tail), arb(0, tail))


# In the following rectangles |Re z|<=1, |Im z|<=32*cos_cutoff.
# The three-term recurrence gives |P_l(z)|<=(2|z|+1)**l.
# At argument 1, (2l+1)|j_l/h_l|<=2/(l!)².
legendre_bound=2*(1+(32*cos_cutoff)**2).sqrt()+1
tail_complex = 2*legendre_bound**(last+1)/math.factorial(last+1)**2/(1-legendre_bound/(last+2)**2)
monomial_coeffs = [acb(0) for _ in range(last+1)]
for l in range(last+1):
    for m in range(l//2+1):
        val = ((-1)**m * math.factorial(2*l-2*m)
               / arb(2**l * math.factorial(m)*math.factorial(l-m)*math.factorial(l-2*m)))
        monomial_coeffs[l-2*m] += coefficients[l]*val


def projected_energy(cos_low, cos_high, n_s, n_u):
    cn = interval(cos_low, cos_high)
    sn_min = max(arb(0), (1-cos_high*cos_high).lower()).sqrt()
    sn_max = max(arb(0), (1-cos_low*cos_low).upper()).sqrt()
    sn = interval(sn_min, sn_max)
    # Logarithmic lateral cells integrate the lower weight du/u directly.
    growth = arb(32)**(arb(1)/n_u)
    u_edges = [growth**j for j in range(n_u+1)]
    partial = arb(0)
    for j in range(n_u):
        ulo, uhi = u_edges[j], u_edges[j+1]
        decay = (-2*b*uhi).exp()
        for i in range(n_s):
            sl = -1+2*arb(i)/n_s
            sr = -1+2*arb(i+1)/n_s
            s = interval(sl, sr)
            s2_min = arb(0) if s.contains(0) else min(sl*sl, sr*sr)
            s2_max = max(sl*sl, sr*sr)
            ga2_low = max(arb(0), (s2_min+ulo**2-1).lower())
            ga2_high = (s2_max+uhi**2-1).upper()
            ga = interval(ga2_low.sqrt(), ga2_high.sqrt())
            z = acb(sn*s, cn*ga)
            high, low = angular_column(z,tail_complex), angular_column(z.conjugate(),tail_complex)
            product = max(arb(0), abs(high).lower())*max(arb(0), abs(low).lower())
            partial += 4*decay*growth.log()*(sr-sl)*product
    return partial


def main():
    n_tilt, n_s, n_u = 24, 44, 56
    near_bounds = []
    margins=[]
    for i in range(n_tilt):
        val = projected_energy(cos_cutoff*arb(i)/n_tilt, cos_cutoff*arb(i+1)/n_tilt, n_s, n_u)
        near_bounds.append(val.lower())
        odd=(moment_lower*cos_cutoff*arb(i)/(n_tilt*2*power))**2
        margins.append((val.lower()/power-phase-(1-odd)*b.tan()+odd/b.tan()).lower())
    margin = min(margins)
    print("H and total angular power", phase, power)
    print("away quadratic violation", away_violation)
    print("near minimum evanescent/power and excess", min(near_bounds)/power, margin)
    assert margin > 0


if __name__ == "__main__":
    main()
