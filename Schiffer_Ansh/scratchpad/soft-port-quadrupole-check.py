"""Rational interval check of an odd signed port probe at J_2(R)=0."""
from fractions import Fraction as F
from math import factorial


S = 10**21


def rational(a, b=1):
    return (a * S // b, -((-a * S) // b))


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[1], -x[0]


def mul(x, y):
    a = [u * v for u in x for v in y]
    return min(a) // S, -((-max(a)) // S)


def divpos(x, n):
    return x[0] // n, -((-x[1]) // n)


def trig(x, sine=False):
    """Taylor at zero, with an absolute remainder for real |x|<6."""
    assert 0 <= x[0] and x[1] < 6*S
    term = rational(1)
    value = (0, 0)
    for j in range(48):
        coeff = ([0, 1, 0, -1] if sine else [1, 0, -1, 0])[j % 4]
        if coeff:
            value = add(value, term if coeff == 1 else neg(term))
        term = divpos(mul(term, x), j + 1)
    return value[0] - term[1], value[1] + term[1]


def bessel(n, r, j):
    """Alternating scaled J_n series truncated after index j."""
    z = r**2 / 4
    return sum((-z)**i * factorial(n) / (factorial(i) * factorial(n + i))
               for i in range(j + 1))


def run():
    rlo, rhi = F("5.1356"), F("5.1357")
    assert bessel(2, rlo, 19) > 0 > bessel(2, rhi, 20)
    # Scaled J_3 is positive through rhi: its cubic truncation decreases
    # in z=r²/4 (quadratic derivative with negative discriminant).
    assert bessel(3, rhi, 3) > 0
    # Scaled J_5, J_6 decrease on this short interval; J_6 and J_7 are
    # positive through rhi by their linear lower truncations.
    assert bessel(6, rhi, 1) > 0 and bessel(7, rhi, 1) > 0
    assert 5 * bessel(5, rhi, 19) - rhi**2 * bessel(6, rlo, 20) / 12 > 0
    # Machin's identity, with rigorous alternating arctangent truncations.
    def atan(x, end):
        return sum((-1)**i * x**(2*i+1) / (2*i+1) for i in range(end + 1))
    plo = 16*atan(F(1, 5), 13) - 4*atan(F(1, 239), 14)
    phi = 16*atan(F(1, 5), 14) - 4*atan(F(1, 239), 13)
    pi = (rational(plo.numerator, plo.denominator)[0],
          rational(phi.numerator, phi.denominator)[1])
    r = (rational(rlo.numerator, rlo.denominator)[0],
         rational(rhi.numerator, rhi.denominator)[1])
    count = 1024
    sums = {j: (0, 0) for j in [0, 1, 3, 7]}
    for i in range(count):
        angle = mul(pi, rational(2*i+1, 4*count))
        cs = trig(angle)
        x = mul(r, cs)
        half = neg(trig(x))
        half = (max(half[0], 0), max(half[1], 0))
        sums[0] = add(sums[0], mul(mul(x, trig(x, True)), half))
        cosines = [rational(1), cs]
        for j in range(2, 8):
            cosines.append(add(mul(mul(rational(2), cs), cosines[-1]),
                               neg(cosines[-2])))
        for j in [1, 3, 7]:
            sums[j] = add(sums[j], mul(half, cosines[j]))
    boxes = {}
    for j, val in sums.items():
        val = divpos(val, count)
        # The mean absolute distance to a midpoint is pi/(8*count).
        lip = 30 if j == 0 else 6 + j
        err = divpos(mul(rational(lip), pi), 8*count)[1]
        boxes[j] = (F(val[0]-err, S), F(val[1]+err, S))
    D, A1, A3, A7 = (boxes[j] for j in [0, 1, 3, 7])
    assert A1[0] > 0 and A7[0] > 0
    assert 49-rhi**2 > F("4.75")**2
    # Odd multiplier n=1 is +1, n=3 is -3, n=5 is positive, n=7
    # is at least sqrt(49-R²); all higher multipliers are positive.
    bound = D[1] - 2*A1[0]**2 + 6*max(abs(i) for i in A3)**2 - F("9.5")*A7[0]**2
    assert bound < -F("0.07")
    print("upper bound for finite regular energy:", float(bound))


if __name__ == "__main__":
    run()
