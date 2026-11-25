"""Certify Gaussian receiver determinants for the triple-resonant spherical shell."""

import math
from fractions import Fraction

from hard_shell_annulus_certificate import Box, PI


ORDER = 22


def atan_small(x):
    assert 0 < x.lo <= x.hi < 0.25
    term, value = x, x
    for j in range(1, 22):
        term = -term*x.square()
        value = value + term/(2*j+1)
    return value.widen(abs(float((term*x.square()/45).lo)) +
                       abs(float((term*x.square()/45).hi)))


def geometry():
    delta = Box(1/9, 1/3)
    for _ in range(25):
        delta = atan_small((PI+delta)/(1+PI*(2*PI+delta)))
    assert 0.15 < delta.lo < delta.hi < 0.16
    # The series are alternating with decreasing term sizes on this interval.
    sine_term, cosine_term = delta, Box(1)
    sine, cosine = sine_term, cosine_term
    for j in range(1, 12):
        sine_term = -sine_term*delta.square()/((2*j)*(2*j+1))
        cosine_term = -cosine_term*delta.square()/((2*j-1)*(2*j))
        sine, cosine = sine+sine_term, cosine+cosine_term
    return (PI, Box(0), Box(-1)), (2*PI+delta, sine.widen(1e-32), cosine.widen(1e-32))


def regular_series(radius, modified, terms):
    """Enclose j_l or i_l via its power series and the next-term tail."""
    leading = Box(1)
    result = []
    sign = 1 if modified else -1
    for degree in range(ORDER+1):
        term, value = leading, leading
        for j in range(1, terms+1):
            term = sign*term*radius.square()/(2*j*(2*degree+2*j+1))
            value = value+term
        ratio = radius.square()/(2*(terms+1)*(2*degree+2*terms+3))
        assert ratio.hi < 0.5
        error = (2*ratio*term)
        result.append(value.widen(max(abs(float(error.lo)), abs(float(error.hi)))))
        leading = leading*radius/(2*degree+3)
    return result


def scattering(radius, sine, cosine):
    regular = regular_series(radius, False, 42)
    singular = [-cosine/radius, -cosine/radius.square()-sine/radius]
    for l in range(1, ORDER):
        singular.append((2*l+1)*singular[l]/radius-singular[l-1])
    assert singular[-1].hi < singular[-2].lo < -1
    # The y_l recurrence now preserves decreasing y_l<-1 for every l>=ORDER.
    result = []
    for j, y in zip(regular, singular):
        denominator = j.square()+y.square()
        result.append((j.square()/denominator, -j*y/denominator))
    return result


def readings(radius_data, width):
    amplitudes = scattering(*radius_data)
    weights = regular_series(width, True, 180)
    parallel, transverse = [Box(0), Box(0)], [Box(0), Box(0)]
    forward, backward = [Box(0), Box(0)], [Box(0), Box(0)]
    legendre_zero = Box(1)
    for l in range(ORDER+1):
        multiplier = (2*l+1)*weights[l]/weights[0]
        for component, coefficient in enumerate(amplitudes[l]):
            term = multiplier*coefficient
            forward[component] = forward[component]+term
            backward[component] = backward[component]+(-1)**l*term
            if l % 2 == 0:
                parallel[component] = parallel[component]+term
                transverse[component] = transverse[component]+legendre_zero*term
        if l % 2 == 0:
            legendre_zero = -legendre_zero*(l+1)/(l+2)
    # |i_l/i_0|<=1, |j_l(r)|<=r^l/(2l+1)!! by Poisson's integral.
    first = ORDER+1
    tail = Fraction(7**first, math.prod(range(1, 2*first, 2)))
    tail /= 1-Fraction(7, 2*first+1)
    assert tail < Fraction(1, 10**8)
    return tuple(tuple(component.widen(1e-8) for component in pair)
                 for pair in (parallel, transverse, forward, backward))


def abs_lower(x):
    return max(0, float(x.lo), -float(x.hi))


def transverse_waist_forward(radius_data, width, complex_length):
    """The waist is perpendicular to d with |p|^2=width^2-complex_length^2."""
    amplitudes = scattering(*radius_data)
    weights = regular_series(complex_length, True, 180)
    normalization = regular_series(width, True, 180)[0]
    argument = width/complex_length
    polynomials = [Box(1), argument]
    for l in range(1, ORDER):
        polynomials.append(((2*l+1)*argument*polynomials[l]-l*polynomials[l-1])/(l+1))
    total = [Box(0), Box(0)]
    for l in range(ORDER+1):
        factor = (2*l+1)*weights[l]*polynomials[l]/normalization
        for component in range(2):
            total[component] = total[component]+factor*amplitudes[l][component]
    # Integrating |P_l(d.omega) exp(i p.omega)| against a probability preserves its bound 1.
    return [value.widen(1e-8) for value in total]


def run():
    inner, outer = geometry()
    print(f"outer radius in [{float(outer[0].lo):.12f}, {float(outer[0].hi):.12f}]")
    for width in [Box(1)/10, Box(1), Box(10), Box(100)]:
        pd, td, fd, bd = readings(outer, width)
        pk, _, fk, bk = readings(inner, width)
        determinant = pd[0]*td[1]-pd[1]*td[0]
        difference_sq = (pd[0]-pk[0]).square()+(pd[1]-pk[1]).square()
        forward_sq = (fd[0]-fk[0]).square()+(fd[1]-fk[1]).square()
        backward_sq = (bd[0]-bk[0]).square()+(bd[1]-bk[1]).square()
        assert abs_lower(determinant) > 1e-5 and difference_sq.lo > 0.008
        print(f"tau={float(width.lo):6.2f}  |quadrature determinant| >= "
              f"{abs_lower(determinant):.9g}  squared parallel measurement gap >= "
              f"{float(difference_sq.lo):.9g}; forward / backward squared gaps >= "
              f"{float(forward_sq.lo):.9g}, {float(backward_sq.lo):.9g}")
    for label, width, length in [("crossing ray at impact 4", Box(5), Box(3)),
                                 ("outer tangent", 5*outer[0]/3, 4*outer[0]/3)]:
        rd = transverse_waist_forward(outer, width, length)
        rk = transverse_waist_forward(inner, width, length)
        gap = (rd[0]-rk[0]).square()+(rd[1]-rk[1]).square()
        assert gap.lo > 0
        magnitudes = [value[0].square()+value[1].square() for value in (rd, rk)]
        assert magnitudes[0].lo > magnitudes[1].hi and magnitudes[1].lo > 1
        print(f"{label}: squared one-Gaussian measurement gap >= {float(gap.lo):.9g}; "
              f"outer squared magnitude >= {float(magnitudes[0].lo):.9g}, "
              f"inner squared magnitude <= {float(magnitudes[1].hi):.9g}")


if __name__ == "__main__":
    run()
