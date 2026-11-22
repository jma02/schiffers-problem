"""One fixed Gaussian receiver. Verify two physical disks and a shape-derivative cone."""

from fractions import Fraction
from math import factorial

from hard_disk_stationary_node_certificate import bessel_at
from hard_shell_annulus_certificate import Box


CUTOFF = 42
TAIL = 1e-12


def beam_modes(first, second):
    """Coefficients of exp(first e^it + second e^-it), orders 0 through CUTOFF."""
    assert 0 <= min(first, second) and max(first, second) <= 11
    assert first*second <= 7.5**2
    # The first discarded term is biggest at m=0, and the later ratio is <1/50.
    bound = Fraction(15, 2)**122 / factorial(61)**2
    assert bound * Fraction(50, 49) < Fraction(1, 10**55)
    lead = Box(1)
    weights = []
    for m in range(CUTOFF + 1):
        term = lead
        total = term
        for j in range(1, 61):
            term = term * (first*second) / (j*(j+m))
            total = total + term
        weights.append(total.widen(1e-55))
        lead = lead * first / (m+1)
    return weights


def modal_data(radius):
    js, ys = bessel_at(Box(radius), CUTOFF+1)
    m = CUTOFF+1
    assert ys[m].hi < ys[m-1].lo < -1
    ratio = 1 / (Fraction(2*m, radius)-1)
    assert 2 / Fraction(float(-ys[m].hi)) / (1-ratio) < Fraction(float(TAIL))
    data = []
    for j, y in zip(js[:m], ys[:m]):
        norm = j.square()+y.square()
        assert norm.lo > 0
        data.append((j, j/norm, -y/norm))
    return data


def scalar(modes, pos, neg, normalizer):
    real, imag = Box(0), Box(0)
    for m, (j, re, im) in enumerate(modes):
        coefficient = (pos[m]+neg[m] if m else pos[0])/normalizer
        real = real + coefficient*j*re
        imag = imag + coefficient*j*im
    # Each complex Fourier coefficient of the translated normalized beam has modulus <=1.
    return real.widen(TAIL), imag.widen(TAIL)


def cone(modes, pos, neg, normalizer, spots):
    t = Box(spots)/1000
    cosine, sine = (1-t.square())/(1+t.square()), 2*t/(1+t.square())
    c, s = Box(1), Box(0)
    dr, di, gr, gi = [Box(0) for _ in range(4)]
    for m, (_, re, im) in enumerate(modes):
        re, im = ((re, im), (-im, re), (-re, -im), (im, -re))[m % 4]
        factor = (2 if m else 1)*c
        dr, di = dr+factor*re, di+factor*im
        even = (pos[m]+neg[m] if m else pos[0])*c
        odd = (pos[m]-neg[m])*s
        scale = ((-1)**m)/normalizer
        gr = gr + scale*(even*re-odd*im)
        gi = gi + scale*(even*im+odd*re)
        c, s = c*cosine-s*sine, s*cosine+c*sine
    dr, di, gr, gi = [value.widen(TAIL) for value in (dr, di, gr, gi)]
    vr, vi = dr*gr-di*gi, dr*gi+di*gr
    triples = []
    for first in range(3):
        second = (first+1) % 3
        det = vr[first]*vi[second]-vi[first]*vr[second]
        assert det.lo > 0
        triples.append(float(det.lo))
    return vr, vi, triples


def main():
    weights = beam_modes(6.5, 6.5)
    outer = modal_data(8)
    inner = modal_data(4)
    outer_result = scalar(outer, weights, weights, weights[0])
    inner_result = scalar(inner, beam_modes(5.5, 7.5), beam_modes(7.5, 5.5), weights[0])
    for label, result in [('outer', outer_result), ('inner', inner_result)]:
        print(label, [(float(x.lo), float(x.hi)) for x in result])
    assert outer_result[0].lo > inner_result[0].hi + 1
    shifted_outer = scalar(outer, beam_modes(10, 3), beam_modes(3, 10), weights[0])
    shifted_inner = scalar(inner, beam_modes(9, 4), beam_modes(4, 9), weights[0])
    for label, result in [('offset outer', shifted_outer), ('offset inner', shifted_inner)]:
        print(label, [(float(x.lo), float(x.hi)) for x in result])
    assert shifted_outer[0].lo > shifted_inner[0].hi + 1.12
    for label, pos, neg, spots in [
        ('center focus', weights, weights, [699, 434, -254]),
        ('tangent focus', beam_modes(10.5, 2.5), beam_modes(2.5, 10.5), [80, 565, 260]),
    ]:
        real, imag, determinants = cone(outer, pos, neg, weights[0], spots)
        print(label, "cone real bounds", real.lo, real.hi)
        print(label, "cone imag bounds", imag.lo, imag.hi)
        print(label, "cone cyclic determinant lower bounds", determinants)


if __name__ == "__main__":
    main()
