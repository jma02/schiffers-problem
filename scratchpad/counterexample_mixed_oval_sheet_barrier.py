"""Rational checks for the product-coordinate barrier of the mixed central oval.

No boundary solvers or floating-point libraries are needed. Shape constants in
the fixed-sector check are the radial and aperture envelopes in the proof.
"""

from fractions import Fraction as F

PI_LO = F("3.14159")
PI_HI = F("3.14160")
C = F(3, 4)
A_MIN, A_MAX = 10**4, 10**5


def geometry():
    lo, hi = F("1.45"), F(21)
    center = (lo + hi) / 2
    width = (hi - lo) / 2
    # The larger angular half-span is 144 degrees.
    half = F(144, 180) * PI_HI
    allowance = F(".12")
    baseline = F(".065")
    for low, high in [(F("1.86"), F("2.085")), (F("3.61"), F("4.04"))]:
        radius = max(abs(low - center), abs(high - center)) / width
        level = radius**40 + ((half - allowance) / (half - baseline)) ** 40
        assert level < 1
        print("sector level upper on", str(float(low)), str(float(high)), float(level))
    # The distant angular windows have separated D10 orbits.
    half = F(279, 360) * PI_HI
    assert ((18 - center) / width) ** 40 + (
        (half - F(".06")) / (half - F(".052"))
    ) ** 40 < 1
    for sign in (-1, 1):
        for j in range(10):
            if (sign, j) == (1, 0):
                continue
            assert all(
                abs((sign * x + 36 * j - y + 180) % 360 - 180) >= 9
                for x in (F("4.5"), F("85.5"))
                for y in (F("4.5"), F("85.5"))
            )
    assert F(".12") < PI_LO / 20
    # Each relevant weighted sum of allowed center angles is far from zero.
    sector_gap = min(
        abs((i * x + j * y + 180) % 360 - 180)
        for i, j in [(9, 1), (1, 9)]
        for x in [18, 90]
        for y in [18, 90]
    )
    assert sector_gap == 108 and F(".504") + 10 * allowance < sector_gap * PI_LO / 180


def wide_geometry():
    inner, outer = F("1.78"), F(21)
    center, width = (inner + outer) / 2, (outer - inner) / 2
    half = F(140, 180) * PI_HI
    # On either radial band the center separation is 80 degrees.
    for low, high, baseline, allowance in (
        (F("1.86"), F("2.085"), F(".44"), F(".49")),
        (F("3.61"), F("4.04"), F(".11"), F(".145")),
    ):
        radius = max(abs(low - center), abs(high - center)) / width
        level = radius**80 + ((half - allowance) / (half - baseline)) ** 80
        assert level < 1
        print("wide-sector level upper on", float(low), float(high), float(level))
    gap = min(
        abs((9 * x + y + 180) % 360 - 180)
        for x in (F(140, 9), F(140, 9) + 80)
        for y in (0, 80)
    )
    assert gap == 140 and F(".504") + F(".49") + 9 * F(".145") < gap * PI_LO / 180
    half = F(279, 360) * PI_HI
    assert ((18 - center) / width) ** 80 + (
        (half - F(".06")) / (half - F(".052"))
    ) ** 80 < 1


def product_barrier():
    # q=zw, |q|=rho=(3/4)*a^(1/4). Set b=a^(1/4), 10<=b<18.
    assert 18**4 > A_MAX
    rho_min = C * 10
    small_q = (1 + F(1, A_MIN)) / rho_min
    error = C**4 + small_q + C**4 / 10
    assert error < F(".482") < F(".504") - F(".504") ** 3 / 6
    lo_ratio = 10 * (1 - C**4 - small_q) - C**4
    hi_ratio = 10 * (1 + C**4 + small_q) + C**4
    assert lo_ratio > F("5.18") and hi_ratio < F("14.82")
    # M^10/(a*rho) lies between the ratios; m^10=rho^10/M^10.
    assert F("3.6") ** 10 < lo_ratio * A_MIN * rho_min
    assert F("5.5") ** 10 > hi_ratio * A_MAX * C * 18
    assert F("1.85") ** 10 < C**9 * 10**5 / hi_ratio
    assert F("2.8") ** 10 > C**9 * 18**5 / lo_ratio
    # Sharper ranges for the fixed a=10000.
    assert F("3.62") ** 10 < lo_ratio * A_MIN * rho_min
    assert F("4.024") ** 10 > hi_ratio * A_MIN * rho_min
    assert F("1.864") ** 10 < C**9 * 10**5 / hi_ratio
    assert F("2.071") ** 10 > C**9 * 10**5 / lo_ratio
    print("product-phase disk radius upper", float(error))


def sheets():
    r = F("1.8")
    assert (1 + F("1.2") * r**10) / A_MIN < F(".044")
    assert r * r / (1 - F(".044")) < F("1.85") ** 2
    # On 1/1.85 < |t| < 1.85 and |q-1|=.05.
    assert (1 + F(".2") * F("1.85") ** 10) * F("1.05") ** 5 + 1 < A_MIN * F(".05")
    # Real coangular chart h in [.8,1.2], q on circles c*a^(1/4).
    # Divide the Rouche bound by a*|q|.
    assert F("1.2") * F(".8") ** 4 + (1 + F(1, A_MIN)) / (F(".8") * 10) < 1
    assert F(".8") * F("1.2") ** 4 > 1 + (1 + F(1, A_MIN)) / (F("1.2") * 10)
    # Coercivity after complex radial pullback.
    d = (1 + F(1, A_MIN)) / 8
    assert d < F(".126") - F(".126") ** 3 / 6
    hlog = F("2.042")
    assert hlog**2 * (1 - F(".2") ** 2) > 4
    mu = (hlog * (1 + d) / (4 - 5 * d) + 2 * F("1.05") ** 4 / A_MIN) / 2
    assert mu + mu**2 < F(1, 2)
    assert F(".126") / 4 < PI_LO / 12
    print(
        "angular log-derivative bound",
        float(mu),
        "ellipticity margin",
        float(F(1, 2) - mu - mu**2),
    )


if __name__ == "__main__":
    product_barrier()
    sheets()
    geometry()
    wide_geometry()
