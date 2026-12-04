"""Circle barriers for the sound-soft unit disk at k=129/20, using python-flint."""

from math import factorial

from flint import acb, arb, ctx


def hankels(z, count):
    values = [acb(z.bessel_j(n), z.bessel_y(n)) for n in (0, 1)]
    for n in range(1, count - 1):
        values.append(2 * n / z * values[-1] - values[-2])
    return values


def circle_boxes(z, terms, tail, margin):
    """Certify the whole half-circle by midpoint bounds on dyadic intervals."""
    pi = arb.pi()
    slope = z + sum(n * abs(term) for n, term in enumerate(terms))
    pending = [(0, 0)]
    leaves = 0
    maximum_depth = 0
    while pending:
        index, depth = pending.pop()
        half_width = pi / (2 ** (depth + 1))
        theta = (2 * index + 1) * half_width
        plane = acb(0, z * theta.cos()).exp()
        scattered = sum(term * (n * theta).cos() for n, term in enumerate(terms))
        if abs(plane - scattered) - slope * half_width - tail > margin:
            leaves += 1
            maximum_depth = max(maximum_depth, depth)
        else:
            assert depth < 20, "circle lower bound failed"
            pending.extend([(2 * index, depth + 1), (2 * index + 1, depth + 1)])
    return leaves, maximum_depth


def main():
    ctx.prec = 160
    k = arb(129) / 20
    cutoff = 30
    j = [k.bessel_j(n) for n in range(cutoff)]
    h = [acb(j[n], k.bessel_y(n)) for n in range(cutoff)]
    phases = [acb(1), acb(0, 1), acb(-1), acb(0, -1)]
    coeff = [(1 if n == 0 else 2) * phases[n % 4] * j[n] / h[n]
             for n in range(cutoff)]
    s = k / 2
    tail = 2 * s**cutoff / factorial(cutoff) / (1 - s / (cutoff + 1))
    assert tail < arb("2e-17")

    total_leaves = 0
    max_depth = 0
    radii = [arb(6 + 2 * i) / 5 for i in range(25)]
    for radius in radii:
        z = k * radius
        terms = [c * value for c, value in zip(coeff, hankels(z, cutoff))]
        leaves, depth = circle_boxes(z, terms, tail, arb("0.002"))
        total_leaves += leaves
        max_depth = max(max_depth, depth)
    far = sum(abs(term) for term in terms) + tail
    assert far < arb("0.96")
    print(f"25 barriers |U|>0.002, {total_leaves} terminal angular intervals, "
          f"maximum depth {max_depth}")
    print("far scattered upper bound from r=54/5:", far.str(9))

    slope = k * abs(j[0]) * abs(h[1]) / abs(h[0])
    slope += sum(2 * abs(j[n]) * (k + n) for n in range(2, cutoff, 2))
    segments = 1024
    step = (radii[-1] - radii[0]) / segments
    for i in range(segments):
        r = radii[0] + (2 * i + 1) * step / 2
        values = hankels(k * r, cutoff)
        scattered = sum(((-1) ** (n // 2)) * coeff[n] * values[n]
                        for n in range(0, cutoff, 2))
        assert abs(1 - scattered) - slope * step / 2 - tail > arb("0.1")
    print(f"{segments} transverse-ray intervals |U|>0.1, "
          f"radial slope {slope.str(9)}")

    assert all(abs(value) < 1 for value in hankels(arb(1), 2))
    eps = arb("1e-10")
    assert k * (radii[0] - 1 - 2 * eps) > 1
    correction = (arb(7).sqrt() * 500000 + k * 7 * 1600) * eps / 4
    assert correction < arb("0.00004")
    assert (5 * arb.pi() / 2)**2 - arb(1) / 4 > k**2
    print("uniform physical-field correction <", correction.str(9))


if __name__ == "__main__":
    main()
