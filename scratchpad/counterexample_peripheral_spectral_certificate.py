"""Exact spectral exclusion for the best thirteen-owner insertion (record 1).

All coefficients, residual bounds, and interval tests use fractions and integers.
The two columns are real cos/sin Helmholtz trials, with denominator 10**16.
"""

import json
import math
from fractions import Fraction as F
from pathlib import Path

J = F("3.8317059702075125")
TRIALS = {
    "3.83170596951537": """-1057528574286 -5784361656753170 9020612803314 -158988064029 742010624148 139400035820 -623195948431 -26897046290 4658411957 1067697102 -7209837822 231689779 10334928702 13019011 5077405501 72622858 2030990848 16599079 229533687 -3867768 -464705 728067 -82717 871141 69360 131121 -3840 28213 1409 35482 945 8263 -213 8157276520008606 -5338874454415 116376619078 -560654528854 51925242274 -462655976756 -17775683138 3675491582 815189250 1233265645 138920794 16078661274 -45633871 -6607913343 -29331677 453451318 20942002 846459373 8168012 100720 -2456874 -63762 -206479 -3703 237268 2044 -29367 -1310 9764 1134 33306 710""",
    "3.831705973326205": """5531684116015 8157274147901983 -5041250023808 -115569290456 533305933466 94954516593 -470499820037 -19649613675 2877180986 545388926 -1254139929 25263337 -3204913707 -273508066 -11942458635 -52135100 584326420 34095165 847380989 5183049 129904 -4151148 -172910 -240567 2174 92947 -4217 -140221 -2878 15043 2204 46837 943 5784365001966073 -8855994741737 -151547843429 903202315323 -77542745640 612552881939 24702790998 -4968097324 -1184078215 -8036709529 51622179 3336143716 -6374930 -8079669291 -140569273 -3821455926 -30176403 -229408431 8392654 679698 -938076 48592 -1179556 -65891 -27032 5149 -89977 -5032 -108215 -2270 -13473 432""",
}


def convolve(A, B):
    C = [(0, 0)] * (len(A) + len(B) - 1)
    for i, (x, y) in enumerate(A):
        for j, (a, b) in enumerate(B):
            c, d = C[i + j]
            C[i + j] = c + x * a - y * b, d + x * b + y * a
    return C


def integers(A):
    den = math.lcm(*(v.denominator for pair in A for v in pair))
    return [(int(den * x), int(den * y)) for x, y in A], den


def laurent(cs):
    d = (len(cs) - 1) // 2
    positive = [(cs[k] / 2, -cs[k + d] / 2) for k in range(1, d + 1)]
    return [(a, -b) for a, b in reversed(positive)] + [(cs[0], F(0))] + positive


def enclosure(q, coeff, h):
    L = 9
    terms = 22
    d = (len(h) - 1) // 2
    M = (len(coeff) - 1) // 2
    assert coeff[1] ** 2 + coeff[M + 1] ** 2 > F("0.99")
    trial = laurent(coeff)
    h_norm = sum(abs(a) + abs(b) for a, b in h)
    hp, den = integers(h)
    powers = [[(1, 0)]]
    for _ in range(L):
        powers.append(convolve(powers[-1], hp))
    table = []
    tail = F(0)
    for n in range(M + 1):
        scale = F(1)
        ts = [F(0)] * (L + 1)
        err = F(0)
        for j in range(terms):
            power = n + 2 * j
            if power > L:
                ratio = power * h_norm / (L + 2)
                assert ratio < 1
                err += (
                    abs(scale)
                    * math.comb(power, L + 1)
                    * h_norm ** (L + 1)
                    / (1 - ratio)
                )
            for ell in range(min(L, power) + 1):
                ts[ell] += scale * math.comb(power, ell)
            scale *= -q * q / (4 * (j + 1) * (n + j + 1))
        ratio = (q * (1 + h_norm)) ** 2 / (4 * (terms + 1) * (n + terms + 1))
        assert ratio < 1
        err += abs(scale) * (1 + h_norm) ** (n + 2 * terms) / (1 - ratio)
        for mode, (a, b) in zip(range(-M, M + 1), trial):
            if abs(mode) == n:
                tail += err * (abs(a) + abs(b))
        table.append(ts)
    bound = [(F(0), F(0))] * (2 * (M + d * L) + 1)
    for ell, pow_h in enumerate(powers):
        series = [
            (a * table[abs(m)][ell], b * table[abs(m)][ell])
            for m, (a, b) in zip(range(-M, M + 1), trial)
        ]
        ip, dt = integers(series)
        conv = convolve(pow_h, ip)
        full_den = dt * den**ell
        for j, (a, b) in enumerate(conv):
            i = (L - ell) * d + j
            c, e = bound[i]
            bound[i] = c + F(a, full_den), e + F(b, full_den)
    eps = tail + sum(abs(a) + abs(b) for a, b in bound)
    assert F(1, 2) < 1 - q * q / 32
    # All of the unscaled disk r<1/2 is present. Orthogonality gives
    # ||trial||^2 >= .99*pi/256 > .01. The enclosing area is below four.
    radius = q * q * 2 * eps / (F(1, 10) - 2 * eps)
    return eps, radius


def bessel_bound(x, terms):
    c = F(1)
    s = c
    t = x * x / 4
    for j in range(1, terms + 1):
        c *= -t / (j * (j + 1))
        s += c
    return s


def main():
    # J1(x)/(x/2) decreases on 0<=x<=3.832. Its derivative with respect to
    # t=x^2/4 is at most -1/2+t/6-t^2/48+t^3/720; this polynomial increases.
    t = F("3.832") ** 2 / 4
    assert -F(1, 2) + t / 6 - t * t / 48 + t**3 / 720 < 0
    e = F(1, 10**14)
    assert bessel_bound(J - e, 23) > 0 and bessel_bound(J + e, 22) < 0
    path = Path(__file__).with_name("counterexample_peripheral_shape_candidates.json")
    coeff = json.loads(path.read_text(), parse_float=F)[1]["wall"]
    # Scale physical lengths by J/k. Replacing j_{1,1} with J in the
    # constant term changes the polar radius by less than e/J.
    h = laurent([v / J for v in coeff])
    hn = sum(abs(a) + abs(b) for a, b in h)
    assert hn < F(".01")
    # The exact scaled domain is squeezed by dilating the rational-radius
    # domain by 1 +/- tiny, so its eigenvalues satisfy the same scaling squeeze.
    tiny = F(1, 10**13)
    assert e / J < (1 - hn) * tiny
    intervals = []
    for qs, vector in TRIALS.items():
        q = F(qs)
        v = [F(int(i), 10**16) for i in vector.split()]
        eps, radius = enclosure(q, v, h)
        assert eps < F("5e-12") and radius < F("1.5e-9")
        intervals.append(
            ((q * q - radius) / (1 + tiny) ** 2, (q * q + radius) / (1 - tiny) ** 2)
        )
        print(
            "trial wavenumber, numerical display of rational trace and eigenvalue error bounds",
            float(q),
            float(eps),
            float(radius),
        )
    (lo1, hi1), (lo2, hi2) = intervals
    assert 12 < lo1 < hi1 < J * J < lo2 < hi2 < 16
    print(
        "Passed: the second and third scaled eigenvalues are simple, one on each side of J^2."
    )


if __name__ == "__main__":
    main()
