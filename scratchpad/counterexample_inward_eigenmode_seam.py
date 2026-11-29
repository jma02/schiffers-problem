"""A real accessible nonanalytic seam of both revised native two-sector hosts."""

from counterexample_exponential_end_access import (
    C,
    BOX,
    iv,
    num,
    anchor,
    q_coeffs,
    expi,
)
from counterexample_inward_parameter_barrier import DEG, REC, params

ANGLE = num([".7319", ".7322"])
SCALE = num([".995", ".997"])
THETA = num("33.4") * DEG - num(".016")
BETA = THETA - ANGLE
NDISK = num(".8")
END = num(".709")


def span(a, b):
    return num([a.a, b.b])


def cc(x):
    return C(x.real, -x.imag)


def seam(path):
    inner, p, x = params(path)
    assert p[0] > 0 and p[2] > num(".016")
    assert THETA + num("63.6") * DEG > p[3]
    cap = num("1.858")
    height = num(".00001")
    width = (21 - inner) / 2
    H = 40 * DEG - num(".44")
    diff = THETA - 40 * DEG
    chi = 1 - height / (num(".9") * (cap - inner))
    # At the first root only the small sector is present. Derivative of the
    # radial superellipse term has negative sign and magnitude greater than 7.
    y = diff / (H + span(chi, num(1)) * x[15])
    assert abs(y) < num(".4") and abs(diff) > 0
    assert (1 - height / width) ** 80 + y**80 < 1
    assert 80 / width * (1 - height / width) ** 79 > 7
    assert (
        80 * abs(y) ** 80 * abs(x[15]) / (num(".9") * (cap - inner) * (H + chi * x[15]))
        < 1
    )
    assert abs(THETA - 220 * DEG + 2 * iv.pi) > (140 * DEG - num(".44") + abs(x[15]))
    Old = span(inner, inner + height)
    S = x[0] + sum(
        x[m] * iv.cos(m * THETA) + x[6 + m] * iv.sin(m * THETA) for m in range(1, 7)
    )
    upper = num(".071")
    lower = num("-.36")
    E = iv.exp(4 * S / (upper - lower))
    shift = upper * (-lower) * (E - 1) / (upper - lower * E)
    base = Old + span(chi, num(1)) * shift
    assert base < num("1.94")
    R = base - p[0]
    assert R > num("1.708") and R < num("1.719")
    print(path.name, "physical first-seam radius", float(R.a), float(R.b), flush=True)
    return R


def continue_ray(steps=1000):
    q = q_coeffs()
    qprime = {m - 1: m * c for m, c in q.items()}
    qsecond = {m - 2: m * (m - 1) * c for m, c in q.items() if m != 1}

    def value(coefficients, t):
        return sum(c * t**m for m, c in coefficients.items())

    e = expi(BETA)
    conje = cc(e)
    norm = span(num("-.1780"), num("-.17730"))
    assert (anchor(norm.a, q) * conje).imag < 0
    assert (anchor(norm.b, q) * conje).imag > 0
    z0 = anchor(norm, q)
    assert (z0 * conje).real > 0
    r0 = abs(z0)
    unit = expi(norm)
    t = unit
    V = C(0, 0)
    h = END / steps
    worst = num(-100)
    max_width = 0.0
    for j in range(steps):
        # Local existence and the entire step follow by the strict speed
        # bound in this complex box around every possible initial point.
        pad = 16 * h
        Y = t + C(BOX * pad, BOX * pad)

        assert abs(Y) > 0

        F = e * iv.exp(-value(q, Y))
        if not abs(F) < 16:
            raise AssertionError(("step speed", j, Y, F))
        Vp = -conje / cc(Y) ** 2
        W = NDISK * unit + V + num([0, 1]) * h * Vp
        deriv = (cc(W) * Vp).real
        if not deriv < 0:
            raise AssertionError(("tangent disk", j, deriv, Y))
        worst = max(worst, deriv.b)
        Fi = e * iv.exp(-value(q, t))
        d = value(qprime, t)
        dy = value(qprime, Y)
        ddy = value(qsecond, Y)
        rem = h**3 / 6 * (2 * dy**2 - ddy) * F**3
        t = t + h * Fi - h**2 * d * Fi**2 / 2 + rem
        V = V + h * Vp
        max_width = max(max_width, float(t.real.delta.b), float(t.imag.delta.b))
    assert worst < num("-.0583")
    R = SCALE * (r0 + END)
    assert R > num("1.719")
    print(
        "launch normal angle interval",
        float(norm.a),
        float(norm.b),
        "unscaled wall radius",
        float(r0.a),
        float(r0.b),
        flush=True,
    )
    print(
        "physical radius recovered through",
        float(R.a),
        float(R.b),
        "min margin to seam",
        float((R - num("1.719")).a),
        flush=True,
    )
    print(
        "upper disk radial derivative (one half)",
        float(worst.b),
        "max t-box width",
        max_width,
        "terminal t",
        t,
        "terminal |companion|",
        abs(z0 + V),
        flush=True,
    )


if __name__ == "__main__":
    seam(REC)
    seam(REC.with_name("counterexample_two_inward_faces_fitted.json"))
    continue_ray()
