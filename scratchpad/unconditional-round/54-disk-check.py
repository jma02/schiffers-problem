"""Certify a simple zero inside the continued field of a prescribed-plane disk."""

from ctypes import c_int
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path

helpers = run_path(str(Path(__file__).with_name("29-guard-check.py")))
bessel = helpers["bessel"]
mpfr = helpers["mpfr"]
for function in (mpfr.mpfr_sin, mpfr.mpfr_cos):
    function.argtypes = [helpers["mp"], helpers["mp"], c_int]

zero = (F(0), F(0))


def round_out(x, upper):
    """Use 100 significant binary bits with outward rational rounding."""
    if x == 0:
        return F(0)
    step = F(2) ** (abs(x.numerator).bit_length() - x.denominator.bit_length() - 100)
    n = x / step
    return (-((-n) // 1) if upper else n // 1) * step


def add(x, y):
    return round_out(x[0] + y[0], False), round_out(x[1] + y[1], True)


def scale(x, n):
    return (n * x[0], n * x[1]) if n >= 0 else (n * x[1], n * x[0])


def mul(x, y):
    products = [a * b for a in x for b in y]
    return round_out(min(products), False), round_out(max(products), True)


def abs_hi(x):
    return max(abs(x[0]), abs(x[1]))


def abs_lo(x):
    return max(x[0], -x[1], 0)


def square(x):
    return abs_lo(x) ** 2, abs_hi(x) ** 2


def cadd(x, y):
    return add(x[0], y[0]), add(x[1], y[1])


def cmul(x, y):
    return (add(mul(x[0], y[0]), scale(mul(x[1], y[1]), -1)),
            add(mul(x[0], y[1]), mul(x[1], y[0])))


def cscale(x, v):
    return mul(x[0], v), mul(x[1], v)


def itimes(x):
    return scale(x[1], -1), x[0]


def hankel(m, x):
    return bessel(mpfr.mpfr_jn, m, x), bessel(mpfr.mpfr_yn, m, x)


def trig(function, x):
    # Reuse the directed MPFR endpoint conversion with a unary function.
    return bessel(lambda out, _order, arg, rnd: function(out, arg, rnd), 0, x)


def trig_box(function, x):
    # sin and cos are 1-Lipschitz on the real axis.
    mid = F(float((x[0] + x[1]) / 2))
    err = max(abs(mid - end) for end in x)
    return add(trig(function, mid), (-err, err))


def main():
    r = F(5844085834622, 2**45)
    theta = F(10580563781511, 2**45)
    radius = F(1, 2**30)
    omit = 100
    assert r - radius > F(5, 32) and r + radius < 1
    y2, y3 = (hankel(m, F(2))[1] for m in (2, 3))
    assert -y3[1] > 1 and -y3[1] > -y2[0] and y2[1] < 0
    for m in (0, 1):
        assert sum(map(abs_hi, hankel(m, F(5, 32)))) < 8

    # The tail bounds all center values, first derivatives and box Hessian entries.
    first = F(3136 * (omit + 1)**3 * omit * (omit - 1) * 14**omit,
              factorial(omit))
    # Successive majorants have ratio 14(m+2)^3/((m+1)^3(m-1)) < 1/2.
    assert F(14, omit - 1) * F(omit + 2, omit + 1)**3 < F(1, 2)
    tail = 2 * first
    assert tail < F(3, 10**30)

    hr = [hankel(m, r) for m in range(omit + 1)]
    hu = [sum(map(abs_hi, hankel(m, r - radius))) for m in range(omit + 2)]
    cos_t = trig(mpfr.mpfr_cos, theta)
    sin_t = trig(mpfr.mpfr_sin, theta)
    phase = scale(cos_t, r)
    wave = trig_box(mpfr.mpfr_cos, phase), trig_box(mpfr.mpfr_sin, phase)
    U = wave
    wall_sum = (zero, zero)  # i*pi times the radial conormal at r=2
    wall_angular_derivative = F(0)
    Ur = cscale(itimes(wave), cos_t)
    Ut = cscale(itimes(wave), scale(sin_t, -r))
    hess = [F(2), F(2), F(2)]  # incident rr, r-theta and theta-theta bounds
    for m in range(omit):
        j, y = hankel(m, F(2))
        den = add(square(j), square(y))
        assert den[0] > 0
        inv = 1 / den[1], 1 / den[0]
        weight = 1 if m == 0 else 2
        coeff = cscale((square(j), scale(mul(j, y), -1)), scale(inv, weight))
        wall_coeff = cscale((j, scale(y, -1)), scale(inv, weight))
        for _ in range(m % 4):
            coeff = itimes(coeff)
            wall_coeff = itimes(wall_coeff)
        cos_m = trig(mpfr.mpfr_cos, m * theta)
        sin_m = trig(mpfr.mpfr_sin, m * theta)
        wall_sum = cadd(wall_sum, cscale(wall_coeff, cos_m))
        wall_angular_derivative += weight * m / max(abs_lo(j), abs_lo(y))
        prev = hr[m - 1] if m else cscale(hr[1], (-1, -1))
        hp = cscale(cadd(prev, cscale(hr[m + 1], (-1, -1))), (F(1, 2), F(1, 2)))
        term = cmul(coeff, hr[m])
        U = cadd(U, cscale(term, scale(cos_m, -1)))
        Ur = cadd(Ur, cscale(cmul(coeff, hp), scale(cos_m, -1)))
        Ut = cadd(Ut, cscale(term, scale(sin_m, m)))
        mag = weight * abs_hi(j) / max(abs_lo(j), abs_lo(y))
        hess[0] += mag * (hu[abs(m - 2)] + 2 * hu[m] + hu[m + 2]) / 4
        hess[1] += mag * m * (hu[abs(m - 1)] + hu[m + 1]) / 2
        hess[2] += mag * m**2 * hu[m]
    U, Ur, Ut = [tuple(add(v, (-tail, tail)) for v in z) for z in (U, Ur, Ut)]
    hess = [v + tail for v in hess]
    # Beyond m=99 the sums of 2/(m-2)! and 2m/(m-2)! are each
    # at most twice the first omitted term.
    wall_tail = F(4, factorial(omit - 2))
    wall_error = wall_tail + radius * (wall_angular_derivative + omit * wall_tail)
    wall_lower = max(abs_lo(x) for x in wall_sum) - wall_error
    assert wall_lower > F(1, 100)

    assert max(map(abs_hi, U)) < F(7, 10**11)
    # Bounds for J(center) minus the integer matrix [[1738,-255],[1107,342]].
    errors = [[abs_hi(add(Ur[0], (-1738, -1738))), abs_hi(add(Ut[0], (255, 255)))],
              [abs_hi(add(Ur[1], (-1107, -1107))), abs_hi(add(Ut[1], (-342, -342)))]]
    assert max(map(sum, errors)) < F(6, 10)
    assert all(v < hi for v, hi in zip(hess, (1781000000, 275000000, 45680000)))
    inverse_norm = F(1107 + 1738, 1738 * 342 + 255 * 1107)
    jacobian_error = max(map(sum, errors)) + radius * (hess[0] + 2 * hess[1] + hess[2])
    contraction = inverse_norm * jacobian_error
    motion = inverse_norm * max(map(abs_hi, U))
    assert contraction < F(1, 50) and motion + contraction * radius < radius
    print("k=1, disk radius=2, r and theta center numerators over 2^45:", 5844085834622, 10580563781511)
    print("box radius: 2^-30")
    print("center residual infinity norm < 7e-11")
    print("box Hessian (rr, r-theta, theta-theta) < (1781000000, 275000000, 45680000)")
    print("tail after orders 0 through 99 < 3e-30")
    print("physical wall in the same angular interval: |i*pi*U_r(2,theta)| > 1/100")
    print("contraction constant < 1/50; unique transverse zero in box")


if __name__ == "__main__":
    main()
