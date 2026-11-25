"""Validate unmodified soft obstacle identification from the sole 3.93/4.07 ball squeeze."""

import math
import sys
from soft_radius_four_guard_certificate import arb, ii, degree, legendre_table, leg_d, absolute_hankel_bound


def modes(r, last):
    wave = (ii*r).exp()
    values = [-ii*wave/r, -wave*(1+ii/r)/r]
    for ell in range(1,last):
        values.append((2*ell+1)*values[-1]/r-values[-2])
    return values


at_endpoint = '--endpoint' in sys.argv
lower_radius = arb('4.40' if at_endpoint else '3.93')
b = arb('4.50' if at_endpoint else '4.07')
weight = (b-lower_radius).tan()/2
last = 80
hb = modes(b, last)
coeff = [-(2*l+1)*ii**l*(h.real/h + ii*weight/(b*h)**2) for l,h in enumerate(hb[:degree+1])]
tail_order = degree + 1
factorial = math.prod(range(1, 2*tail_order, 2))
# |h_l(b)|>= (2l-1)!!/b^(l+1), and (2l+1)|j_l(b)|<= b^l/(2l-1)!!.
trial_tail = 2*(b**tail_order/factorial + weight*(2*tail_order+1)*b**(tail_order-1)/factorial)
ell0 = last+1
q_tail = 2*(2*ell0+1)*(b**(ell0+1)/math.prod(range(1,2*ell0,2)))**2
q = (4*arb.pi()/b**2*(q_tail+sum((2*l+1)/abs(h)**2 for l,h in enumerate(hb)))).sqrt()


def physical_error(min_r):
    hr = modes(min_r,last)
    ratio2 = (b/min_r)**2
    spectral_tail = (4*min_r).exp()*ratio2**(last+2)*((2*last+3)/(1-ratio2)+2*ratio2/(1-ratio2)**2)
    q_point = ((spectral_tail+sum((2*l+1)*abs(h/g)**2 for l,(h,g) in enumerate(zip(hr,hb))))
               /(4*arb.pi()*b**2)).sqrt()
    return weight*q*q_point + trial_tail


def main():
    labels = ('7.50','10','13','16','19','22','25','28') if at_endpoint else ('7.06','10','13','16','19','22','25')
    outer = arb(labels[-1])
    assert arb(labels[0])-lower_radius < arb.pi()
    assert trial_tail < arb('2e-15' if at_endpoint else '1e-15')
    left, right = arb('4.492'), arb('4.497')
    assert left.sin() - left * left.cos() > 0
    assert right.sin() - right * right.cos() < 0
    assert left**2/arb('4.5')**2 + (1/arb('4.4')**2 - 1/arb('4.5')**2)*arb.pi()**2/4 > 1
    print('Dirichlet sphere pressure norm <',float(q.upper()),'center truncation <',float(trial_tail.upper()))
    remote_scattered = sum(abs(c)*absolute_hankel_bound(l,outer) for l,c in enumerate(coeff))
    remote = remote_scattered + physical_error(outer)
    assert remote < arb('0.91' if at_endpoint else '0.9')
    print('all true shapes, r>=',labels[-1], 'scattered amplitude <',float(remote.upper()))

    cells = 8192
    for label in labels:
        r = arb(label)
        modal = [c*h for c,h in zip(coeff,modes(r,degree))]
        du = r + sum(abs(a)*d for a,d in zip(modal,leg_d))
        sample = arb(1)
        for j in range(cells):
            x = arb(2*j+1-cells)/cells
            val = (ii*r*x).exp()+sum(a*p for a,p in zip(modal,legendre_table(x)))
            sample = sample.min(abs(val))
        lower = sample-du/cells-physical_error(r)
        assert lower > arb('0.004')
        print('r=',label,'true guard minimum >',float(lower.lower()))

    first, end = arb(labels[0]), arb(labels[-1])
    hb0 = [absolute_hankel_bound(l,first) for l in range(degree+2)]
    amplitudes = [c*p for c,p in zip(coeff,legendre_table(arb(0)))]
    radial_lip = sum(abs(a)*(l*hb0[l]/first+hb0[l+1]) for l,a in enumerate(amplitudes))
    cells = 512
    sample = arb(1)
    for j in range(cells):
        r = first + (end-first)*(2*j+1)/(2*cells)
        value = 1 + sum(a*h for a,h in zip(amplitudes,modes(r,degree)))
        sample = sample.min(abs(value))
    connector = sample - radial_lip*(end-first)/(2*cells) - physical_error(first)
    assert connector > arb('0.2')
    print('true equatorial connector minimum >',float(connector.lower()))


if __name__ == '__main__':
    main()
