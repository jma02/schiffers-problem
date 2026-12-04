"""Nine strict trial directions survive a length-1.44 straight central slit."""
from fractions import Fraction as Fr
from math import factorial
from flint import arb, ctx

from radial_transfer_check import angular_disk_counts


def ball(x):
    return arb(x.numerator)/x.denominator


def radial_polynomial(n, z):
    # A rational approximation to one Bessel profile, with exact rim zero.
    result = {}
    for i in range(1, 15):
        coefficient = (-1)**i*(z/2)**(n+2*i)/(factorial(i)*factorial(n+i))
        result[n+2*i] = coefficient
        result[n] = result.get(n, 0)-coefficient
    return result


def integral_product(f, g, s, a):
    # Integrate f(r)g(r)r^s from a to 1. Only the logarithm needs a ball.
    algebraic = Fr(0)
    logarithmic = Fr(0)
    for i, fi in f.items():
        for j, gj in g.items():
            power = i+j+s+1
            if power == 0:
                logarithmic += fi*gj
            else:
                algebraic += fi*gj*(1-a**power)/power
    result = ball(algebraic)
    if logarithmic:
        assert a > 0
        result -= ball(logarithmic)*ball(a).log()
    return result


def deriv(f):
    return {n-1: n*v for n, v in f.items() if n}


def energy(f, g, a, angular_order, k):
    return (integral_product(deriv(f), deriv(g), 1, a)
            + angular_order**2*integral_product(f, g, -1, a)
            - ball(k*k)*integral_product(f, g, 1, a))


def main():
    ctx.prec = 180
    k, a = Fr('7.5357'), Fr('.72')
    assert angular_disk_counts('7.5357')[:4] == [2, 2, 1, 1]
    f = radial_polynomial(2, Fr('5.13562'))
    g = radial_polynomial(4, Fr('7.58834'))
    # On a<r<1, h=t(1-t), t=(r-a)/(1-a).
    h = {0: -a/(1-a)**2, 1: (1+a)/(1-a)**2, 2: -1/(1-a)**2}
    q11 = arb.pi()*energy(f, f, Fr(0), 2, k)
    q22 = arb.pi()*energy(g, g, Fr(0), 4, k)
    q12 = arb(0)
    for m, c in zip([1, 3, 5, 7, 9], map(Fr,
                    ['.114', '.102', '.092', '.067', '.050'])):
        # Angular cross factor is int sign(sin theta) sin(n theta) cos(m theta).
        q12 += ball(c*Fr(8, 4-m*m))*energy(f, h, a, m, k)
        q22 += 2*ball(c*Fr(16, 16-m*m))*energy(g, h, a, m, k)
        q22 += arb.pi()*ball(c*c)*energy(h, h, a, m, k)
    determinant = q11*q22-q12*q12
    assert q11 < -5 and q22 < arb('-.006') and determinant > arb('.03')
    print('Strict negative two-dimensional trial matrix:')
    print(q11.str(12), q12.str(12), q22.str(12))
    print('Determinant', determinant.str(12))


if __name__ == '__main__':
    main()
