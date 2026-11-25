"""Outward-rounded certificate for the 3D spherical bound, using integer arithmetic."""

from math import factorial, isqrt


SCALE = 10**24
ORDER = 18
SUBDIVISIONS = 256


class Box:
    def __init__(self, low, high):
        self.low = low
        self.high = high

    def __add__(self, other):
        return Box(self.low + other.low, self.high + other.high)

    def __neg__(self):
        return Box(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        values = (self.low * other.low, self.low * other.high,
                  self.high * other.low, self.high * other.high)
        return Box(min(values) // SCALE, -(-max(values) // SCALE))

    def __truediv__(self, other):
        assert other.low > 0
        reciprocal = Box(SCALE**2 // other.high, -(-SCALE**2 // other.low))
        return self * reciprocal

    def square(self):
        low = 0 if self.low <= 0 <= self.high else min(self.low**2, self.high**2)
        return Box(low // SCALE, -(-max(self.low**2, self.high**2) // SCALE))

    def sqrt(self):
        low = isqrt(max(0, self.low) * SCALE)
        high = isqrt(max(0, self.high) * SCALE) + 1
        return Box(low, high)


def rational(n, d=1):
    return Box(n * SCALE // d, -(-n * SCALE // d))


ZERO = rational(0)
ONE = rational(1)
TWO = rational(2)
RATIO = rational(8, 5)
PI_LOWER = rational(314159, 100000)


def trig_small(q, sine):
    term = q if sine else ONE
    result = term
    for index in range(1, 9):
        first = 2 * index if sine else 2 * index - 1
        term = -term * q.square() / rational(first * (first + 1))
        result = result + term
    # |q| <= 1. Taylor's next term has magnitude <= 1/18!.
    error = rational(1, factorial(18)).high
    return result + Box(-error, error)


def polynomial(coefficients, q):
    result = ZERO
    for coefficient in reversed(coefficients):
        result = result * q + coefficient
    return result


def rotated(real, imag, count):
    return ((real, imag), (-imag, real), (-real, -imag), (imag, -real))[count % 4]


def mode_data(order):
    a, b = [ONE], [ONE]
    for p in range(1, order + 1):
        m = order - p + 1
        a.append(a[-1] * rational(2 * m, p * (order + m)))
        b.append(b[-1] * rational(2 * m, (2 * m - 1) * (order + m) * p))
    loss = [rational(i) * value for i, value in enumerate(b)]
    re_poly, im_poly = [], []
    for p, coeff in enumerate(a):
        real, imag = rotated(coeff, ZERO, -p)
        re_poly.append(real)
        im_poly.append(imag)
    return re_poly, im_poly, b, loss


MODES = [mode_data(i) for i in range(ORDER + 1)]


def estimate(q, ratio=RATIO):
    cosine = trig_small(q, False)
    sine = trig_small(q, True)
    q2 = q.square()
    beta = ONE - rational(4) * q2 / PI_LOWER.square()
    g2, gr2, kernel2, center = ZERO, ZERO, ZERO, ZERO
    leading = ONE
    inv_radius = ONE / ratio
    for order, (pa, pb, poly, loss) in enumerate(MODES):
        # leading = q^l / (2l-1)!!
        count = 2 * order + 1
        re_poly = polynomial(pa, q)
        im_poly = polynomial(pb, q)
        sq = polynomial(poly, q2)
        gamma = rational(order + 1) - polynomial(loss, q2) / sq
        gr = leading * (cosine * re_poly - sine * im_poly) / sq
        gi = -leading * (sine * re_poly + cosine * im_poly) / sq
        gr, gi = rotated(gr, gi, order)
        if order == 0:
            gr = gr - ONE + q2 / rational(6)
            gi = gi + q
        weight = rational(count) / gamma
        g2 = g2 + weight * (gr.square() + gi.square())
        gr2 = gr2 + weight * gr.square()
        outgoing_ratio = inv_radius * (polynomial(poly, (ratio * q).square()) / sq).sqrt()
        kernel2 = kernel2 + weight * outgoing_ratio.square()
        # Normalized spherical j_l(q) is an alternating series with successive
        # terms whose magnitude ratio is <= 1/[2m(2l+2m+1)] for q <= 1.
        term, bessel = ONE, ONE
        for m in range(1, 9):
            term = -term * q2 / rational(2 * m * (2 * order + 2 * m + 1))
            bessel = bessel + term
        berr = rational(1, factorial(18)).high
        bessel = (bessel + Box(-berr, berr)) * leading / rational(count)
        jr, ji = rotated(bessel, ZERO, order)
        if order == 0:
            jr = jr - ONE
        cr = gr / (TWO * beta * gamma) - jr
        ci = gi / (TWO * beta * gamma) - ji
        center = center + rational(count) * outgoing_ratio * (cr.square() + ci.square()).sqrt()
        leading = leading * q / rational(count)
        inv_radius = inv_radius / ratio
    # l>=19: Bessel forcing/center have factorial decay; the kernel uses
    # S_l(Lq)<=e<3, gamma_l>=1 and the full geometric sum in l.
    tail_tiny = rational(1, 10**12)
    g2 = g2 + Box(0, tail_tiny.high)
    gr2 = gr2 + Box(0, tail_tiny.high)
    center = center + Box(0, tail_tiny.high)
    z = ONE / ratio.square()
    geometric = inv_radius.square() * (rational(2 * ORDER + 3) / (ONE - z)
                                        + TWO * z / (ONE - z).square())
    kernel2 = kernel2 + rational(3) * geometric
    rad = ((g2 + q2.square() / rational(20) + q2 * gr2.sqrt() / rational(3)).sqrt()
           + q2 / rational(6)) / (TWO * beta)
    bound = center + kernel2.sqrt() * rad
    return bound, trig_small(ratio * q, False) - bound


if __name__ == "__main__":
    highest = 0
    lowest_margin = SCALE
    for i in range(SUBDIVISIONS):
        left = rational(5 * i, 8 * SUBDIVISIONS)
        right = rational(5 * (i + 1), 8 * SUBDIVISIONS)
        bound, margin = estimate(Box(left.low, right.high))
        highest = max(highest, bound.high)
        lowest_margin = min(lowest_margin, margin.low)
    # Integers are decisive; the displayed decimals are for readability.
    assert highest < SCALE and lowest_margin > 0
    print(f"boxes {SUBDIVISIONS}, modes 0--{ORDER}, sup bound < {highest / SCALE:.9f}")
    print(f"smallest certified positivity margin > {lowest_margin / SCALE:.9f}")
    inner_radius = rational(10, 7)
    closed_exterior_bound = 0
    for i in range(SUBDIVISIONS):
        left = rational(3 * i, 8 * SUBDIVISIONS)
        right = rational(3 * (i + 1), 8 * SUBDIVISIONS)
        q = Box(left.low, right.high)
        outer, _ = estimate(q, inner_radius)
        arg = inner_radius * q
        bound = (outer + trig_small(arg, True)) / trig_small(arg, False)
        closed_exterior_bound = max(closed_exterior_bound, bound.high)
    assert closed_exterior_bound < SCALE
    print(f"closed convex exterior bound at q <= 3/8: {closed_exterior_bound / SCALE:.9f}")
