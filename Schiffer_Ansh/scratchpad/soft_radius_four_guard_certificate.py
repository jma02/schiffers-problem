"""Arb certificate for unmodified C1-radial perturbations of the k=1 radius-four ball."""

import math
import os
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
scratch = next(p for p in (here, *here.parents) if (p / 'connected-field.md').is_file()
               and (p.parent / '.publication' / 'beam-validation-deps').is_dir())
sys.path.insert(0, os.environ.get('SCHIFFER_FLINT', str(scratch.parent / '.publication' / 'beam-validation-deps')))
from flint import acb, arb, ctx

ctx.prec = 140
degree = 24
ii = acb(0, 1)


def hankel_table(r):
    phase = (ii * r).exp()
    ans = [-ii * phase / r, -phase * (1 + ii / r) / r]
    for ell in range(1, degree + 1):
        ans.append((2 * ell + 1) * ans[-1] / r - ans[-2])
    return ans


def absolute_hankel_bound(ell, r):
    return sum(arb(math.factorial(ell + j)) / (math.factorial(j) * math.factorial(ell - j) * (2*r)**j)
               for j in range(ell + 1)) / r


def legendre_table(x):
    ans = [arb(1), x]
    for ell in range(1, degree):
        ans.append(((2*ell+1)*x*ans[-1] - ell*ans[-2]) / (ell+1))
    return ans


ha = hankel_table(arb(4))
coeff = [-(2*ell + 1) * ii**ell * val.real / val for ell, val in enumerate(ha[:degree + 1])]
leg_d = [ell*(ell+1)//2 for ell in range(degree + 1)]


def bound_radial_derivatives(rmin, rmax):
    hb = [absolute_hankel_bound(ell, rmin) for ell in range(degree + 2)]
    hd = [abs(c) * (ell * hb[ell] / rmin + hb[ell+1]) for ell, c in enumerate(coeff)]
    return 1 + sum(hd), 1 + rmax + sum(deriv * weight for deriv, weight in zip(hd, leg_d))


def refined_native_error(eps, tail, tail_du, angular_cells=512, radial_cells=32):
    """L2 integration in incidence cosine, retaining the exact spherical Green kernel norms."""
    panels = []
    for j in range(angular_cells):
        x = arb(2*j + 1 - angular_cells, 1) / angular_cells
        pol = legendre_table(x)
        deriv = [arb(0), arb(1)]
        for ell in range(2, degree + 1):
            deriv.append((2*ell - 1)*pol[ell-1] + deriv[ell-2])
        x_min = arb(max(0, abs(2*j+1-angular_cells)-1)) / angular_cells
        panels.append((x, pol, deriv, (1-x_min**2).sqrt()))
    radial = [arb(0)] * angular_cells
    mixed = [arb(0)] * angular_cells
    for i in range(radial_cells):
        r = 4 + eps * arb(2*i+1-radial_cells, 1) / radial_cells
        h = hankel_table(r)
        h_deriv = [c*(ell*h[ell]/r - h[ell+1]) for ell,c in enumerate(coeff)]
        for j,(x,pol,deriv,_) in enumerate(panels):
            plane = (ii*r*x).exp()
            first = ii*x*plane + sum(a*b for a,b in zip(h_deriv,pol))
            second = (ii-r*x)*plane + sum(a*b for a,b in zip(h_deriv,deriv))
            radial[j] = radial[j].max(abs(first))
            mixed[j] = mixed[j].max(abs(second))
    low, high = 4-eps, 4+eps
    density = high*(high**2+eps**2).sqrt()
    support = low**2/(low**2+eps**2).sqrt()
    f2, g2 = arb(0), arb(0)
    for j,(_,_,_,sine) in enumerate(panels):
        f2 += (tail+eps*radial[j]).upper()**2
        g2 += ((eps*radial[j]+sine*(tail_du+eps*mixed[j]))/low).upper()**2
    f = (4*arb.pi()*density*f2/angular_cells).sqrt()
    grad = (4*arb.pi()*density*g2/angular_cells).sqrt()
    b = (eps*grad + (1+high**2).sqrt()*f)/support.sqrt()
    p = (b + (b**2+high*grad**2).sqrt())/support.sqrt()

    def error_at(r):
        q = 1 - eps / (r-4)
        j2 = 2*arb.pi()/(4*r)*((r+4)/(r-4)).log()
        j4 = 4*arb.pi()/(r**2-16)**2
        return ((density*j2).sqrt()*p/q + (density*(j2/q**2+j4/q**4)).sqrt()*f)/(4*arb.pi())
    return error_at


def main():
    ell = degree+1
    first = arb(4)**ell / math.prod(range(1, 2*ell, 2))
    tail = 2 * first
    tail_du = ell*(ell+1) * first
    low, high, area, support = arb('3.99'), arb('4.01'), arb(210), arb('3.9')
    eps = arb('0.00001')
    dr, dru = bound_radial_derivatives(low, high)
    value_resid = tail + eps*dr
    tang_resid = (tail_du + eps*(dr + dru))/low
    rellich = (area/support).sqrt() * (high*tang_resid + (1 + high)*value_resid)
    pressure = (2*rellich + (area*high).sqrt()*tang_resid) / support.sqrt()
    dist = 7 - high
    physical_error = (area.sqrt()*pressure/dist + area*(1/dist + 1/dist**2)*value_resid)/(4*arb.pi())
    assert physical_error < arb('0.079')
    print('uniform physical value error at r>=7 <', float(physical_error.upper()))

    refined = refined_native_error(arb('0.02'), tail, tail_du)
    print('larger-neighborhood error at r>=7 <', float(refined(arb(7)).upper()))
    remote = sum(abs(c) * absolute_hankel_bound(ell, arb(25)) for ell, c in enumerate(coeff))
    assert remote + physical_error < arb('0.89')
    assert remote + refined(arb(25)) < arb('0.9')
    print('uniform true scattered amplitude at r>=25 <', float((remote+physical_error).upper()),
          'larger family <', float((remote+refined(arb(25))).upper()))

    cells = 4096
    for r_label in ('7', '7.11', '10', '13', '16', '19', '22', '25'):
        r = arb(r_label)
        modal = [a*b for a, b in zip(coeff, hankel_table(r))]
        du = r + sum(abs(a)*b for a,b in zip(modal,leg_d))
        lower = arb(1)
        for j in range(cells):
            mu = arb(2*j + 1 - cells) / cells
            val = (ii*r*mu).exp() + sum(a*b for a,b in zip(modal,legendre_table(mu)))
            lower = lower.min(abs(val))
        lower -= du/cells
        assert lower - physical_error > arb('0.08')
        print('native guard r=', r_label, 'minimum >', float((lower-physical_error).lower()),
              'larger family >', float((lower - refined(r)).lower()))
        if r_label != '7':
            assert lower > refined(r)

    # The equatorial ray mu=0 is available for every physical incidence.
    connector_cells = 512
    leg0 = legendre_table(arb(0))
    amplitudes = [a*b for a,b in zip(coeff,leg0)]
    dr, _ = bound_radial_derivatives(arb(7), arb(25))
    lower = arb(1)
    for j in range(connector_cells):
        r = 7 + arb(18)*(2*j+1)/(2*connector_cells)
        val = 1 + sum(a*b for a,b in zip(amplitudes,hankel_table(r)))
        lower = lower.min(abs(val))
    lower -= 9*dr/connector_cells
    assert lower - physical_error > arb('0.19')
    assert lower - refined(arb(7)) > arb('0.2')
    print('native equatorial connector minimum >', float((lower-physical_error).lower()),
          'larger family >',float((lower-refined(arb(7))).lower()))


if __name__ == '__main__':
    main()
