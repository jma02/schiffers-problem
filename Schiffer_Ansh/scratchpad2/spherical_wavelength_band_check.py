"""Arb certification of the complete finite frequency bridge in three dimensions."""

from fractions import Fraction as F
from math import ceil

from flint import arb, ctx


def exact(q):
    return arb(q.numerator) / q.denominator


def bessel_box(c, h, nu, method):
    f = getattr(c, method)(nu)
    fp = nu * f / c - getattr(c, method)(nu + 1)
    growth = 2 + (nu + 1) / (c - h)
    state = abs(f).max(abs(fp) / growth) * (growth * h).exp()
    error = h * abs(fp) + growth**2 * h**2 * state / 2
    return f + arb(0, error.upper())


def evaluate(x, left, right, ratios, loss):
    c, h = exact((left + right) / 2), exact((right - left) / 2)
    start = ceil(left)
    weights, radial_norms = [], []
    for ell in range(start, start + 4):
        nu = arb(ell) + arb(1) / 2
        if ell not in ratios:
            assert x.bessel_j(nu) > 0
            ratios[ell] = x.bessel_y(nu) / x.bessel_j(nu)
        j = bessel_box(c, h, nu, "bessel_j")
        y = bessel_box(c, h, nu, "bessel_y")
        norm = j**2 + y**2
        weights.append((2 * ell + 1) * (j * y - j**2 * ratios[ell]) / norm)
        radial_norms.append(norm.sqrt())
    best = None
    for i in range(3):
        cosine = 2 / (arb.pi() * exact(left) * radial_norms[i] * radial_norms[i+1])
        weight = weights[i].min(weights[i+1])
        if weight > 0 and cosine < 1:
            lower = weight * (1 - cosine) - loss - arb(ceil(right)**2) / 2
            if best is None or lower.lower() > best:
                best = lower.lower()
    return best


def verify(left, end, xvalue):
    x, ratios = exact(xvalue), {}
    loss = arb(0)
    for ell in range(3):
        nu = arb(ell) + arb(1)/2
        ratio = x.bessel_y(nu) / x.bessel_j(nu)
        loss += (2*ell + 1) * ratio.max(arb(0))
    assert x.bessel_y(arb(9)/2) < x.bessel_y(arb(7)/2) < 0
    count, worst = 0, None
    while left < end:
        right = min(left + F(1, 32), end)
        while True:
            lower = evaluate(x, left, right, ratios, loss)
            if lower is not None and lower > 0:
                break
            right = (right + left) / 2
            assert right - left > F(1, 10000), (left, right, xvalue)
        if worst is None or lower < worst:
            worst = lower
        left = right
        count += 1
    return count, worst


def main():
    ctx.prec = 160
    stages = [("4.48","5.50","3.15"),("5.50","6.20","3.50"),
              ("6.20","6.90","3.90"),("6.90","7.45","4.20"),
              ("7.45","64","4.49")]
    for a, b, x in stages:
        count, worst = verify(F(a), F(b), F(x))
        assert F(x)/F(b) >= F(449,800) or x == "4.49"
        print(f"[{a}, {b}], X={x}: {count} closed boxes, margin > {worst.lower().str(8)}")


if __name__ == "__main__":
    main()
