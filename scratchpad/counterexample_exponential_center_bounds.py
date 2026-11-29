"""Certify two entire Helmholtz trial fields on the closed asymmetric center wall."""

from pathlib import Path
from math import factorial
import json
import numpy as np
from mpmath import iv

iv.dps = 45
num = iv.mpf
cc = iv.mpc
N = 2304
BASE = Path(__file__).with_name("counterexample_exponential_center_trials.json")


def enclosure(x):
    return np.nextafter(float(x.a), -np.inf), np.nextafter(float(x.b), np.inf)


def add(x, y):
    return np.nextafter(x[0] + y[0], -np.inf), np.nextafter(x[1] + y[1], np.inf)


def neg(x):
    return -x[1], -x[0]


def prod(x, y):
    vals = np.stack(
        np.broadcast_arrays(x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    )
    return np.nextafter(np.min(vals, axis=0), -np.inf), np.nextafter(
        np.max(vals, axis=0), np.inf
    )


def cadd(x, y):
    return add(x[0], y[0]), add(x[1], y[1])


def conj(x):
    return x[0], neg(x[1])


def times(x, y):
    return add(prod(x[0], y[0]), neg(prod(x[1], y[1]))), add(
        prod(x[1], y[0]), prod(x[0], y[1])
    )


def realtimes(x, s):
    return prod(x[0], s), prod(x[1], s)


def cbox(x):
    return enclosure(x.real), enclosure(x.imag)


def normmax(x):
    # The Euclidean upper bound is taken in interval arithmetic after conversion
    # of the two binary endpoints. Taking separate maxima costs some sharpness.
    u = np.maximum(abs(x[0][0]), abs(x[0][1]))
    v = np.maximum(abs(x[1][0]), abs(x[1][1]))
    # Use a strictly outward upper bound for the squared norm at each node.
    a = np.nextafter(u * u, np.inf)
    b = np.nextafter(v * v, np.inf)
    return iv.sqrt(num(float(np.max(np.nextafter(a + b, np.inf))))).b


def derivative(coeff, K, z_variable):
    out = {}
    for m, co in coeff.items():
        idx = m - 1 if z_variable else m + 1
        raised = m <= 0 if z_variable else m >= 0
        gain = -K / (abs(m) + 1) if raised else abs(m)
        out[idx] = out.get(idx, 0) + co * gain
    return out


def cnorm(coeff, radius):
    return sum(abs(v).b * radius ** abs(m) for m, v in coeff.items())


def proof():
    record = json.loads(BASE.read_text(), parse_float=str)
    k = num(record["k"])
    K = k**2 / 4
    a, b, c, d = (num(v) for v in record["params"])
    co = {m: cc(*pair) for m, pair in enumerate(record["plus"])}
    co.update({-m: cc(*pair) for m, pair in enumerate(record["minus"]) if m})
    cz = derivative(co, K, True)
    cw = derivative(co, K, False)
    positive = {
        1: cc(c, -d) / 2,
        2: -3 * cc(a, -b) / 2,
        3: cc("-.04"),
        4: -num(".0525") * cc(1, 1) / iv.sqrt(2),
    }
    g = {**positive, **{-m: cc(v.real, -v.imag) for m, v in positive.items()}}
    # Exact closure changes (c,d) by at most 2e-17 in Euclidean norm.
    closure = num("2e-17")
    bound = sum(abs(v).b for v in g.values()) + closure
    assert bound < num(".192")
    power = {0: cc(1)}
    rho = {0: cc(1)}
    for j in range(1, 13):
        nxt = {}
        for q, h in power.items():
            for m, v in g.items():
                nxt[q + m] = nxt.get(q + m, 0) + h * v
        power = nxt
        for q, h in power.items():
            rho[q] = rho.get(q, 0) + h / factorial(j)
    tail = iv.exp(bound) * (closure + bound**13 / factorial(13))
    zcoef = {m + 1: v / (m + 1) for m, v in rho.items() if abs(m) != 1}
    dt = 2 * iv.pi / N
    tgrid = [cc(iv.cos(j * dt), iv.sin(j * dt)) for j in range(N)]

    def collect(values):
        parts = [cbox(w) for w in values]
        return tuple(
            tuple(np.array([q[k][j] for q in parts]) for j in range(2))
            for k in range(2)
        )

    t = collect(tgrid)
    n = np.arange(N)

    def series(coeff):
        out = cbox(cc(0))
        for m, v in coeff.items():
            ix = (m * n) % N
            harmonic = tuple(tuple(e[ix] for e in part) for part in t)
            out = cadd(out, times(cbox(v), harmonic))
        err = enclosure(num([-1, 1]) * tail)
        return cadd(out, (err, err))

    z = series(zcoef)
    rhov = series(rho)
    radius = normmax(z) + iv.exp(bound) * iv.pi / N + num(".0001")
    assert radius < num("1.06")
    grad = cnorm(cz, radius) + cnorm(cw, radius)
    hess = sum(
        cnorm(derivative(p, K, j), radius) for p in (cz, cw) for j in (True, False)
    )
    # Normalized Bessel modes on the real slice satisfy |phi_m|<=|z|^|m|
    # by the normalized Poisson integral for (kr/2)^(-m) m! J_m(kr).
    cap = max(abs(m) for p in (co, cz, cw) for m in p)
    arg = neg(prod(enclosure(K), add(prod(z[0], z[0]), prod(z[1], z[1]))))
    assert max(abs(arg[0]).max(), abs(arg[1]).max()) < 5
    power = cbox(cc(1))
    modes = {}
    cutoff = 24
    for m in range(cap + 1):
        weights = [
            num(factorial(m)) / (factorial(s) * factorial(m + s))
            for s in range(cutoff + 1)
        ]
        u = enclosure(weights[-1])
        for v in reversed(weights[:-1]):
            u = add(enclosure(v), prod(arg, u))
        err = (
            2
            * num(5) ** (cutoff + 1)
            * factorial(m)
            / (factorial(cutoff + 1) * factorial(m + cutoff + 1))
        )
        u = add(u, enclosure(num([-1, 1]) * err))
        modes[m] = realtimes(power, u)
        if m:
            modes[-m] = conj(modes[m])
        power = times(power, z)

    def field(coeff):
        out = cbox(cc(0))
        for m, v in coeff.items():
            out = cadd(out, times(cbox(v), modes[m]))
        return out

    f = field(co)
    fz = field(cz)
    fw = field(cw)
    zpart = times(t, fz)
    wpart = times(conj(t), fw)
    q = cadd(zpart, wpart)
    # Multiplication by i has modulus one.
    ft = times(rhov, cadd(zpart, (neg(wpart[0]), neg(wpart[1]))))
    qerr = (
        normmax(cadd(q, realtimes(t, enclosure(num(".8")))))
        + (grad + num(".8") + iv.exp(bound) * hess) * iv.pi / N
    )
    # Use every third sample (768 roots). Each low Fourier coefficient is
    # bounded by the maximum sample plus alias tails, and there are 768 modes.
    R = num("1.2")
    B = sum(abs(v).b * R ** abs(m) for m, v in g.items()) + closure * R
    coord = R * iv.exp(B)
    M = iv.exp(K * coord**2) * max(
        cnorm(co, coord), (cnorm(cz, coord) + cnorm(cw, coord)) * R * iv.exp(B)
    )
    samples = N // 3
    tail_fourier = 2 * M * R ** (-samples // 2) / (1 - 1 / R)

    def sup(values):
        sampled = tuple(tuple(z[::3] for z in part) for part in values)
        return samples * normmax(sampled) + 2 * tail_fourier

    f_sup = sup(f)
    df_sup = sup(ft)
    print(
        "wall trace",
        float(f_sup.b),
        "angular derivative",
        float(df_sup.b),
        "normal derivative error",
        float(qerr.b),
    )
    print(
        "tube gradient",
        float(grad.b),
        "tube Hessian",
        float(hess.b),
        "radius",
        float(radius.b),
        flush=True,
    )
    assert f_sup < num("2e-9") and df_sup < num("3e-7") and qerr < num(".11")
    assert hess < 120 and grad < 5


if __name__ == "__main__":
    proof()
