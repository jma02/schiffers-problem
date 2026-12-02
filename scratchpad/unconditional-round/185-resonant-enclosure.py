"""Rational checks for the post-resonance enclosure in 185-resonant-enclosure.md."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

trace = run_path(str(Path(__file__).with_name("162-trace.py")))
bessel = trace["bessel_rows"]
squares = trace["abs2_bounds"]
pi_lo = trace["PI"][0]


def up(q):
    """Rational upper square root, retaining relative precision at large orders."""
    q = F(q)
    if q == 0:
        return F(0)
    assert q > 0
    shift = (q.numerator.bit_length() - q.denominator.bit_length()) // 2
    scale = F(2) ** shift
    return scale * trace["usqrt"](q / scale**2)


def down(q):
    assert q > 0
    return 1 / up(1 / q)


def weight(n, band):
    return 2 * n + F(max(band - n, 0), 2)


def trace_bound(a, b, band, n, m, z, use_ratio):
    assert 0 < a < b < z <= 4 and 4 <= band <= n + 1 <= m
    beta = F(band, 2)
    entries = bessel(z, 1)
    # J3 is positive through 4 by the alternating series. Then J2/x^2
    # decreases there to a positive value, and J1/x decreases through z.
    assert bessel(F(4), 2)[2][0][0] > 0 and entries[1][0][0] > 0
    assert z * entries[0][0][0] + (beta - F(1, 2)) * entries[1][0][0] > 0
    assert z * z < 2 * (n + 1) - 1
    gap = z**2 / (z**2 - b**2)

    rows = bessel(b, 8 if use_ratio else m + 1)
    mags = [squares(row) for row in rows]
    t0 = 6 if use_ratio else 4
    assert b**2 * mags[1][1] < t0**2 * mags[0][0] and beta >= max(t0, b)
    rho = a / b
    # log(b/a) <= (b-a)/a; for |j|>n the weight is exactly 2|j|.
    h = (1 + beta * (b - a) / a) * up(
        4 * rho ** (2 * n) * ((n + 1) / (1 - rho**2) + rho**2 / (1 - rho**2) ** 2)
    )
    ell = 1 + h / down(beta)
    delta = b / (2 * n / b - 1) / weight(n + 1, band)
    loss = ell * gap * delta
    assert loss < 1
    p = up(beta + 2 * b)
    force = p + b / down(beta)
    kappa = (beta + t0) / beta
    d0 = p + (ell * gap * (kappa * p + force) + h) / (1 - loss)
    # With large cutoffs normalize by M_n(b). Order monotonicity bounds
    # M_0/M_n by one, and the recurrence bounds M_n/M_{m+1}.
    if use_ratio:
        assert n >= 8 and mags[8][0] >= 1
        d1 = (ell * gap * kappa * up(F(weight(n, band))) + h) / (1 - loss)
        inverse = (1 / (2 * n / b - 1)) ** (m + 1 - n)
    else:
        d1 = (
            ell * gap * kappa * up(weight(n, band) * mags[n][1]) + h * up(mags[0][1])
        ) / (1 - loss)
        inverse = 1 / down(mags[m + 1][0])

    return d0, d1, inverse, loss


def finite_enclosure(a, b, band, n, m, z, radius):
    d0, d1, inverse, loss = trace_bound(a, b, band, n, m, z, use_ratio=m > 16)
    ratio = (1 + 2 * (m + 1) / radius) / (2 * (m + 1) / b - 1)
    assert ratio < 1 and radius > m + 1
    tail = inverse * up(2 / (weight(m + 1, band) * (1 - ratio**2)))
    linear, constant = up(F(2 * m + 1)) + tail * d1, tail * d0
    norm = (linear + up(linear**2 + 4 * constant)) / 2
    field = up(2 / (pi_lo * down(radius**2 - (m + 1) ** 2))) * norm**2
    return field, norm, loss


def weak_column(a, b, band, n, m, z, r):
    """An upper bound for |w| as constant + slope times the measured l2 norm."""
    d0, d1, inverse, _ = trace_bound(a, b, band, n, m, z, use_ratio=False)
    mag2 = [squares(row)[1] for row in bessel(r, m + 1)]
    prev = trace["ratio_previous"]
    ratio = (2 * (m + 1) / r + prev(m + 1, r)) / (2 * (m + 1) / b - prev(m + 1, b))
    assert ratio < 1 and r > b and bessel(r, 1)[1][0][0] > 0
    tail = up(2 * mag2[-1] / (weight(m + 1, band) * (1 - ratio**2))) * inverse
    return tail * d0, up(mag2[0] + 2 * sum(mag2[1:-1])) + tail * d1


def certify():
    trace["verify_constants"]()
    # The global gap estimate also uses 3<j_{1,1}<4 and J0<0 at 11/4.
    assert bessel(F(3), 1)[1][0][0] > 0
    assert bessel(F(4), 1)[1][0][1] < 0
    assert bessel(F(11, 4), 1)[0][0][1] < 0
    assert 16 * squares(bessel(F(5, 2), 1)[1])[1] < 36 * squares(bessel(F(4), 1)[0])[0]
    assert squares(bessel(F(4), 8)[8])[0] > 1

    cases = [
        ("2.5", "2.8", 9, 8, 11, "3.2", 400),
        ("3", "3.166", 15, 14, 18, "3.404", 900),
        ("3.5", "3.566", 37, 36, 39, "3.637", 4200),
        ("3.75", "3.766", 141, 140, 143, "3.778", 53000),
        ("3.8", "3.806", 352, 351, 353, "3.810", 320000),
    ]
    for a, b, band, n, m, z, r in cases:
        field, norm, loss = finite_enclosure(F(a), F(b), band, n, m, F(z), F(r))
        assert field < 1
        print(
            f"kR <= {a}, kr >= {r}: scattered modulus < {float(field):.8f} (rounded)."
        )
        print(
            f"Outgoing coefficient norm bound {float(norm):.6f}; absorption factor {float(loss):.6f}."
        )

    weak_cases = [
        ("2.5", "2.68", 13, 12, 14, "3.353", F(1, 2_000_000)),
        ("3", "3.1", 24, 23, 25, "3.544", F(1, 10**18)),
        ("3.5", "3.56", 45, 57, 94, "3.669", F(1, 10**119)),
    ]
    for a, b, band, n, m, z, maximum in weak_cases:
        fixed, linear = weak_column(F(a), F(b), band, n, m, F(z), F("3.83"))
        assert fixed + linear * maximum < 1
        print(f"kR <= {a}, outgoing norm <= {maximum}: singleton.")

    # Epsilon-uniform bounds in the proof for N=ceil(64/epsilon).
    assert 12**2 * (66 * 8 + 64) < (F(6, 5) * 256) ** 2
    assert 1 + F(6, 5) / down(F(18)) < F(13, 10)
    assert F(16) * F(13, 10) * 8 / 64**2 < F(1, 20)
    assert 1 + (3 * 16 * F(13, 10) + 1) / (1 - F(1, 20)) < 100
    assert 2 * 100 * F(3, 64) ** 3 < F(1, 20)
    assert 9 * 68**2 < 42000
    assert squares(bessel(F(5, 2), 1)[1])[1] < 1
    assert 6 + (16 * F(13, 10) * (7 + 2 * 6) + F(6, 5)) / (1 - F(1, 20)) < 450
    assert F(451, 2 * 2048) + F(1, 1000) < 1
    print("Gap-dependent rival radius 42000/epsilon^2 verified.")


if __name__ == "__main__":
    certify()
