"""Uniform closure of the exponential-curvature family at epsilon = 0.01."""

from math import factorial
from mpmath import iv

iv.dps = 32
interval = iv.mpf
complex_box = iv.mpc


def enclose(a, b, c, d):
    center_c, center_d = interval(c), interval(d)
    radius = interval(".000008")
    assert center_c - radius > interval("-.00298") and center_c + radius < interval(
        "-.00295"
    )
    assert center_d - radius > interval(".00295") and center_d + radius < interval(
        ".00298"
    )
    positive = {
        1: complex_box(center_c, -center_d) / 2,
        2: -3 * complex_box(interval(a), -interval(b)) / 2,
        3: complex_box("-.04"),
        4: -interval(".0525") * complex_box(1, 1) / iv.sqrt(2),
    }
    q = {**positive, **{-m: complex_box(v.real, -v.imag) for m, v in positive.items()}}
    bound = sum(abs(v).b for v in q.values()) + radius
    assert bound < interval(".192")
    power = {0: complex_box(1)}
    moment = complex_box(0)
    for n in range(1, 13):
        nxt = {}
        for i, coef in power.items():
            for j, v in q.items():
                nxt[i + j] = nxt.get(i + j, 0) + coef * v
        power = nxt
        moment += power.get(1, 0) / factorial(n)
    error = iv.exp(bound) * bound**13 / factorial(13)
    residual = abs(moment).b + error
    lower = iv.exp(-bound) / 2
    assert residual < lower * radius
    lipschitz = 3 * iv.exp(bound) * (interval(".04") + iv.exp(bound) - 1 - bound)
    assert lipschitz < interval(".22")
    print("closure-control Lipschitz bound <", float(lipschitz.b))
    print("uniform first moment at the proposed center <", float(residual.b))
    print(
        "Hessian lower bound >",
        float(lower.a),
        "closure-control displacement <",
        float((residual / lower).b),
    )

    return residual / lower


def check():
    both = [".000025", ".000035"]
    enclose(both, both, "-.00296699", ".00296683")
    error = enclose(
        ".00002999178523635138",
        ".000028447998204655944",
        "-.0029669891093563527",
        ".002966833618992021",
    )
    assert error < interval("1e-14")


if __name__ == "__main__":
    check()
