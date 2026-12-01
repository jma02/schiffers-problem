"""Certify the translated soft disk's negative boundary work at k=j_{1,1}.

Run: python 109-disk-sign-certificate.py. Requires mpmath. Only interval
arithmetic on rational expressions is used. All infinite sums have explicit
remainders. Equations and sign conventions are in 109-disk-sign.md.
"""

from math import factorial

from mpmath import iv


iv.dps = 70
Q = iv.mpf
I = iv.mpc(0, 1)
SYMMETRIC = Q([-1, 1])
DEGREE = 20
TERMS = 48


def symmetric_error(bound):
    return SYMMETRIC * bound


def atan_inverse(n):
    x = Q(1) / n
    value = sum((-1) ** m * x ** (2*m + 1) / (2*m + 1) for m in range(TERMS))
    return value + symmetric_error(x ** (2*TERMS + 1) / (2*TERMS + 1))


PI = 16 * atan_inverse(5) - 4 * atan_inverse(239)


def logarithm(x):
    z = (x - 1) / (x + 1)
    assert abs(z) < Q(1) / 2
    value = 2 * sum(z ** (2*m + 1) / (2*m + 1) for m in range(TERMS))
    tail = Q(8) / (3 * (2*TERMS + 1) * 2 ** (2*TERMS + 1))
    return value + symmetric_error(tail)


def euler_constant():
    n = 128
    value = sum(Q(1) / j for j in range(1, n + 1)) - 7 * logarithm(Q(2)) - Q(1) / (2*n)
    for order, denominator in ((2, 12), (4, -120), (6, 252), (8, -240), (10, 132)):
        value += Q(1) / (denominator * n ** order)
    return value + symmetric_error(Q(691) / (32760 * n ** 12))


GAMMA = euler_constant()
HARMONIC = [Q(0)]
for j in range(1, TERMS + 2):
    HARMONIC.append(HARMONIC[-1] + Q(1) / j)


def bessel_series(n, x, second_kind_seed=False):
    """J_n and, when requested for n=0 or 1, the logarithmic series for Y_n."""
    assert 0 < x and x < 4
    half = x / 2
    term = half ** n / factorial(n)
    value = Q(0)
    weighted = Q(0)
    for m in range(TERMS):
        value += term
        if second_kind_seed:
            weighted += term * (HARMONIC[m] + HARMONIC[m + n])
        term *= -(half ** 2) / ((m + 1) * (m + n + 1))
    value += symmetric_error(abs(term))
    if not second_kind_seed:
        return value
    assert n in (0, 1)
    weighted += symmetric_error(4 * (TERMS + 1) * abs(term))
    seed = 2 * (logarithm(half) + GAMMA) * value - weighted
    if n == 1:
        seed -= 1 / half
    return value, seed / PI


def isolate_frequency():
    lo = "3.83170597020751231561443588630815"
    hi = "3.83170597020751231561443588630817"
    assert bessel_series(1, Q(lo)) > 0 and bessel_series(1, Q(hi)) < 0
    # The proof that this is the first positive zero is in the note.
    return Q([lo, hi])


def disk_modes(x, count):
    regular0, y0 = bessel_series(0, x, True)
    regular1, y1 = bessel_series(1, x, True)
    regular = [regular0, regular1] + [bessel_series(n, x) for n in range(2, count + 1)]
    singular = [y0, y1]
    for n in range(1, count):
        singular.append(2 * n * singular[-1] / x - singular[-2])
    assert singular[DEGREE - 1] < 0
    assert singular[DEGREE] < singular[DEGREE - 1] and singular[DEGREE] < -1
    pattern, phase = [], []
    for jn, yn in zip(regular, singular):
        denom = jn**2 + yn**2
        assert denom > 0
        pattern.append(iv.mpc(-jn**2, jn * yn) / denom)
        phase.append(iv.mpc(jn**2 - yn**2, 2 * jn * yn) / denom)
    return pattern, phase


def phase_factor(x):
    assert 0 < x and x < 2
    term = iv.mpc(1)
    value = iv.mpc(0)
    for m in range(TERMS):
        value += term
        term *= I * x / (m + 1)
    tail = symmetric_error(2 * x ** TERMS / factorial(TERMS))
    return value + iv.mpc(tail, tail)


def two_sided_tail(x):
    first = DEGREE + 1
    return 2 * (x / 2) ** first / (factorial(first) * (1 - x / (2 * (first + 1))))


def main():
    k = isolate_frequency()
    radius = Q(13) / 20
    shift = Q(343) / 1000
    s = k * shift
    ref, weights = disk_modes(k, 2 * DEGREE)
    inner, _ = disk_modes(k * radius, DEGREE)
    quarter_turns = [1, -I, -1, I]
    translation = [quarter_turns[n % 4] * bessel_series(n, s) for n in range(DEGREE + 1)]

    modes = range(-DEGREE, DEGREE + 1)
    moved = sum(weights[abs(l+p)] * inner[abs(l)] * translation[abs(p)]
                for l in modes for p in modes)
    fixed = sum(weights[abs(l)] * ref[abs(l)] for l in modes)
    finite_work = (2 * I * (phase_factor(s) * moved - fixed) / PI).real
    tail = 2 / PI * (5 * two_sided_tail(k * radius)
                     + (2 * DEGREE + 1) * two_sided_tail(s) + two_sided_tail(k))
    assert tail < Q("2.33e-14")
    work = finite_work + symmetric_error(tail)
    assert work > Q("-0.04377260411930") and work < Q("-0.04377260411925")
    centered = sum(weights[abs(l)] * inner[abs(l)] for l in modes)
    centered_work = (2 * I * (centered - fixed) / PI).real
    centered_work += symmetric_error(2 / PI * (two_sided_tail(k * radius) + two_sided_tail(k)))
    assert Q("2.250349761499") < centered_work and centered_work < Q("2.250349761501")
    print("k =", iv.nstr(k, 36))
    print("Finite work =", iv.nstr(finite_work, 30))
    print("Absolute tail upper bound < 2.33e-14")
    print("Certified: -0.04377260411930 < mean real work < -0.04377260411925")
    print("Centered control: 2.250349761499 < mean real work < 2.250349761501")


if __name__ == "__main__":
    main()
