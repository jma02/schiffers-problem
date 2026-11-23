"""Validate the signed half-phase slab test on the genuine traveling-wave disk."""

import math
from flint import acb, arb, ctx


def main():
    ctx.prec = 90
    radius = arb("3.84")
    left, right = arb("1.58"), arb("1.53")
    frequency = arb.pi() / (left + right)
    assert frequency > 1
    order = 31
    start = order + 1
    zero, one, ii = arb(0), arb(1), acb(0, 1)
    coeff, conormal = [], []

    def hankel(n, r):
        return acb(r.bessel_j(n), r.bessel_y(n))

    for n in range(order + 1):
        h = hankel(n, radius)
        factor = (1 if n == 0 else 2) * ii**n
        coeff.append(-factor * h.real / h)
        conormal.append(-factor * 2 * ii / (arb.pi() * radius * h))

    # On both cuts r >= right.  Bound discarded Hankels there by Nicholson
    # monotonicity and the three-term recursion from the first omitted order.
    ya, ya_prev = radius.bessel_y(start), radius.bessel_y(start - 1)
    assert ya < ya_prev < 0
    ratio_y = 2 * start / radius - 1
    maximum = abs(hankel(start, right)).max(abs(hankel(start - 1, right)))
    prefactor = 2 * (radius / 2) ** start / math.factorial(start)
    ratio_field = radius / (2 * (start + 1)) * (2 * start / right + 1) / ratio_y
    assert ratio_field < 1 and ratio_y > 1
    tail = prefactor * maximum / abs(ya) / (1 - ratio_field)
    q_tail = 4 / (arb.pi() * radius * abs(ya)) / (1 - 1 / ratio_y)

    def positive(x):
        return x.max(zero)

    # Outer belt integration in polar angle. The factor 2 from the two
    # meridian halves is identical on the belt and on each straight cut.
    lo, hi = (right / radius).acos(), (-left / radius).acos()
    count = 2048
    step = (hi - lo) / count
    q_sup = sum(map(abs, conormal))
    q_lip = sum(n * abs(q) for n, q in enumerate(conormal))
    belt_lip = radius * (frequency * radius * q_sup + q_lip)
    belt = arb(0)
    for j in range(count):
        theta = lo + (arb(j) + one / 2) * step
        z = radius * theta.cos()
        sinus = (frequency * (z + left)).sin()
        q = sum(val * (n * theta).cos() for n, val in enumerate(conormal))
        belt += radius * sinus * positive(-q.imag)
    belt = step * belt - (hi - lo) * (belt_lip * step / 4 + radius * q_tail)

    def half_cut(z):
        length = (radius**2 - z**2).sqrt()
        # Lipschitz estimate per segment, using its smallest radius. The
        # integrated linear loss at midpoint on length h is at most L*h^2/4.
        segments = 24
        nodes_per_segment = 360
        step = length / (segments * nodes_per_segment)
        total = arb(0)
        for seg in range(segments):
            y0 = seg * length / segments
            r0 = (z**2 + y0**2).sqrt()
            hb = [abs(hankel(n, r0)) for n in range(order + 2)]
            lip = abs(coeff[0]) * hb[1]
            for n in range(1, order + 1):
                lip += abs(coeff[n]) * (
                    (hb[n - 1] + hb[n + 1]) / 2 + n * hb[n] / r0
                )
            for j in range(nodes_per_segment):
                y = y0 + (arb(j) + one / 2) * step
                r = (z**2 + y**2).sqrt()
                theta = (z / r).acos()
                h0, h1 = hankel(0, r), hankel(1, r)
                value = (ii * z).exp() + coeff[0] * h0 + coeff[1] * h1 * theta.cos()
                for n in range(1, order):
                    h0, h1 = h1, (2 * n / r) * h1 - h0
                    value += coeff[n + 1] * h1 * ((n + 1) * theta).cos()
                total += step * positive(value.imag)
            total += (length / segments) * (lip * step / 4 + tail)
        return total

    cost = frequency * (half_cut(-left) + half_cut(right))
    print("outer belt lower bound", belt.lower())
    print("two inner signed cut costs, upper bound", cost.upper())
    print("signed excess, lower bound", (belt - cost).lower())
    print("pointwise finite-mode cut tail", tail.upper())
    assert belt > cost
    # J_1 changes sign inside the physical radius, so the first two m=1
    # modes and the smaller ground mode lie strictly below k².
    assert arb(3).bessel_j(1) > 0 and radius.bessel_j(1) < 0


if __name__ == "__main__":
    main()
