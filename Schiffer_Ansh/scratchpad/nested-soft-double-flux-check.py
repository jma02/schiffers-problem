"""Rational volume-gap calibrations for one plane wave at ka=48,160."""
from fractions import Fraction as F


def squared(z):
    return z[0]*z[0]+z[1]*z[1]


def run(a, last, requested_ratio):
    # h_l(a) = exp(i*a) p_l, with p_l an exact rational complex number.
    modes = [(F(0), -F(1, a)), (-F(1, a), -F(1, a*a))]
    for index in range(1, last):
        coefficient = F(2*index+1, a)
        v, w = modes[-1], modes[-2]
        modes.append((coefficient*v[0]-w[0], coefficient*v[1]-w[1]))
    sum_real, sum_imag = F(0), F(0)
    for index, (x, y) in enumerate(modes[:a+1]):
        weight = F(2*index+1)/squared((x, y))
        sum_real += weight*(x*x-y*y)
        sum_imag += weight*2*x*y
    # Every omitted term in Im F(d) is nonnegative. The two absolute
    # coefficients majorize the modulus of the unknown phase correction.
    forward_lower = (F((a+1)**2)-abs(sum_real)-abs(sum_imag))/2
    assert forward_lower > 0

    # At each subsequent order, the reverse triangle inequality in the
    # recurrence makes |p| grow by at least a factor of two.
    assert squared(modes[-1]) >= 4*squared(modes[-2])
    assert F(2*last+1, a) >= F(5, 2)
    pressure_sum = sum(F(2*index+1)/squared(z) for index, z in enumerate(modes))
    pressure_sum += (F(2*last+1, 3)+F(8, 9))/squared(modes[-1])
    # Lower ratio of the new k^(-3) volume gap to the two-nodal-domain
    # bound, with pi < 22/7 and P_D(c) <= 2 P_D(0) for any buried center.
    ratio = 6*a*forward_lower**2/(F(22, 7)**3*pressure_sum)
    assert ratio > requested_ratio
    print(f'ka={a}, forward lower bound {float(forward_lower):.8f}')
    print(f'Pressure series upper bound {float(pressure_sum):.8f}')
    print(f'Rigorous ratio lower bound {float(ratio):.8f} > {float(requested_ratio):g}')


if __name__ == '__main__':
    run(48, 80, F(29, 10))
    run(160, 248, F(104, 10))
