"""Arb certificate for the two-wall neighborhood at the first J_1 mode.

This file does not use the disk layouts. All printed decimal numbers serve
as diagnostics. Each required inequality is checked directly on real balls.
"""

from flint import acb as Z
from flint import arb as R
from flint import ctx


def check(test, description):
    if not test:
        raise ArithmeticError(description)


def root(lo, hi):
    """Enclose a crossing of J_1. Zero separation is proved in the note."""
    lo, hi = R(lo), R(hi)
    sign = lo.bessel_j(1)
    check(sign * hi.bessel_j(1) < 0, "J1 bracket")
    for _ in range(135):
        mid = (lo + hi) / 2
        v = mid.bessel_j(1)
        check(v > 0 or v < 0, "Bisection sign")
        if (v > 0) == (sign > 0):
            lo = mid
        else:
            hi = mid
    return lo.union(hi)


def hankel(x, n):
    return Z(x.bessel_j(n), x.bessel_y(n))


def scaled_table(x, N):
    # F_n = i*pi*(x/2)^n H_n(x)/(n-1)! for n>=1.
    F = [
        None,
        Z(0, 1) * R.pi() * x / 2 * hankel(x, 1),
        Z(0, 1) * R.pi() * x**2 / 4 * hankel(x, 2),
    ]
    for n in range(2, N + 1):
        F.append(F[n] - x**2 / (4 * n * (n - 1)) * F[n - 1])
    return F


def local_checks():
    ctx.prec = 192
    a, b = root("3.83", "3.84"), root("7.01", "7.02")
    h = R("3.76")
    N = 512
    check(R.pi() < a < 2 * R.pi() and b - a < 2 * R.pi(), "J1 zero positions")
    check(
        abs(a.bessel_j(0)) / 2 > R(".15") and abs(b.bessel_j(0)) / 2 > R(".15"),
        "Simple roots",
    )
    Fh, Fa, Fb = [scaled_table(x, N) for x in (h, a, b)]
    # Bound all n >= N by summing the coefficient of the recurrence.
    err = R(".051")
    for j, Fj in zip((h, a, b), (Fh, Fa, Fb)):
        D = j**2 / (4 * (N - 1))
        B = abs(Fj[N - 1]).max(abs(Fj[N])) * D.exp()
        check(abs(Fj[N] - 1) + D * B < err, "Scaled Hankel tail")

    def Gtable(x, Fx):
        return [hankel(x, 0) / hankel(h, 0)] + [u / v for u, v in zip(Fx[1:], Fh[1:])]

    Ga, Gb = Gtable(a, Fa), Gtable(b, Fb)
    invmax = R(0)
    for n in range(1, N + 1):
        A, B = Ga[n - 1] / h, -h / a**2 * Ga[n + 1].conjugate()
        C, D = Gb[n - 1] / h, -h / b**2 * Gb[n + 1].conjugate()
        det = abs(A * D - B * C)
        check(det > 0, "Finite block determinant")
        col1, col2 = 2 * (abs(D) + abs(C)) / det, 2 * (abs(B) + abs(A)) / det
        invmax = invmax.max(col1).max(col2)
    check(invmax < 167, "Finite inverse")
    check(abs(hankel(h, 1)) * a / abs(a.bessel_y(1)) < 4, "Constant block")
    e = 2 * err / (1 - err)
    dl = (1 / a**2 - 1 / b**2) - (1 / a**2 + 1 / b**2) * (2 * e + e**2)
    ktail = 2 * (1 + e) * (1 / h + h / a**2) / dl
    check(dl > 0 and ktail < 44, "Inverse tail")
    print(
        f"Local inverse, finite {float(invmax.upper()):.8g}, tail {float(ktail.upper()):.8g}"
    )

    # Continuation of the normalized modes to a scalar disk.
    for G in (Ga, Gb):
        check(all(abs(z) < 9 for z in G), "Radial factors")
    check(1 + e < 9, "Radial tail")
    check(abs(hankel(h, 1) / hankel(h, 0)) < R("1.02"), "Order zero")
    check(abs(hankel(h, 0) / hankel(h, 1)) < 1, "Order one")
    for n in range(2, N + 1):
        check(h / (2 * (n - 1)) * abs(Fh[n - 1] / Fh[n]) < 1, "Order ratios")
    check(h / (2 * (N - 1)) * (1 + err) / (1 - err) < 1, "Order ratio tail")
    check(9 * R(".07").exp() / h < 3, "Outgoing disk bound")

    d = R(".01")
    for j, outer in zip((a, b), map(R, ("3.84", "7.03"))):
        check(h * outer < j**2 * (1 - d), "Continuation annulus")
        check(
            j * (1 + R(".0001")).sqrt() * R(".001").exp() < outer,
            "Angular strip outer edge",
        )
        check(
            j * (1 - R(".0001")).sqrt() * (-R(".001")).exp() > h,
            "Angular strip inner edge",
        )
        check(j**2 / (2 * h) < 7 and h * R("1.02") / (2 * (1 - d)) < 7, "Radial system")
        check(
            (j / 2 / (1 + R(".5").sqrt())).exp() / (j * R(".5").sqrt()) < 4,
            "J1 disk bound",
        )
        check(
            j**2 * (1 + d) < R("50.3")
            and j**2 * (1 + d) / h < R("13.36")
            and outer < R("13.36"),
            "High modes",
        )
        check(outer / (j**2 * (1 - d)) < 1 / h < R(".272"), "Divisors")

    # All nonlinear estimates use the maximum permitted perturbation.
    eps = R("1e-12")
    A = 2101 * eps
    u = 10 * A
    t = u / d
    H = 16 * u**2 / (1 - 2 * u)
    Hp = 8 * ((1 - 2 * u) ** -2 - 1)
    alpha = R(".15")
    check(t < 1 and (H + A / (1 - t)) / alpha < u, "Graph self-map")
    ks = (Hp + A / d / (1 - t) ** 2) / alpha
    check(ks < R(".001"), "Graph contraction")
    check(
        3 / (1 - t) / alpha / (1 - ks) < 21 and 1 / (1 - t) / alpha / (1 - ks) < 7,
        "Graph dependence",
    )
    kc = 334 * (3 * t / (1 - t) + 21 * A / d / (1 - t) ** 2)
    check(kc < R(".004"), "Outgoing contraction")
    check(334 / (1 - t) < 335 and 335 / (1 - kc) < 337, "Outgoing ball")
    check(
        334 * (1 / (1 - t) + 7 * A / d / (1 - t) ** 2) / (1 - kc) < 340,
        "Incident dependence",
    )
    check(alpha * u - H > A, "Root separation")
    check(Hp + A / (R(".0001") - u) < R(".001"), "Transversality")
    check(2 * u / R(".001") ** 2 < R(".043") and u < R("1e-6"), "Convexity")

    # Bounds for positive disk radii up to one millionth.
    small = R("1e-6")
    check(small.bessel_y(0) < 0 and R.pi() < R("3.15"), "Small disk Y0 and pi")
    check(R(".04").bessel_j(1) > 1 / R(51), "Disk J1")
    check(2 * R.pi() / (1 - R(".04") ** 2 / 8) < 7, "Nonconstant disk modes")
    print("All local and scalar checks passed", flush=True)


if __name__ == "__main__":
    local_checks()
