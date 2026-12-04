"""Certify the phase signs and eigenvalue counts used in the buried data gap."""

from flint import acb, arb, ctx


def disk_count(x):
    """Count disk eigenvalues below x squared by consecutive-order interlacing."""
    values = [x.bessel_j(n) for n in range(11)]
    assert x < 9 and all(v > 0 or v < 0 for v in values)
    radial = total = 0
    for n in range(8, -1, -1):
        radial += int((values[n] > 0) != (values[n + 1] > 0))
        total += radial if n == 0 else 2 * radial
    return total


def main():
    ctx.prec = 128
    k = arb(63) / 10
    epsilon = arb(1) / 10**11
    cutoff, positions, phase_bins = 28, 128, 64
    h = [acb(k.bessel_j(n), k.bessel_y(n)) for n in range(cutoff + 1)]
    assert abs(h[1]) < 2 * abs(h[0])
    assert h[-1].imag < h[-2].imag < 0
    ratio = 2 * cutoff / k - 1
    tail = 2 / abs(h[-1].imag) / (1 - 1 / ratio)
    coeffs = [(1 if n == 0 else 2) * acb(0, 1) ** n / h[n]
              for n in range(cutoff)]
    values = []
    for j in range(positions + 1):
        angle = j * arb.pi() / positions
        values.append(sum(c * (n * angle).cos() for n, c in enumerate(coeffs)))
    half = arb.pi() / (2 * phase_bins)
    counts = []
    for i in range(phase_bins):
        rotation = acb(0, (2 * i + 1) * half).exp()
        last_sign = flips = 0
        for value in values:
            projection = (rotation * value).real
            error = tail + abs(value) * half + arb(1) / 20
            sign = 1 if projection > error else -1 if projection < -error else 0
            if sign and sign != last_sign:
                flips += int(last_sign != 0)
                last_sign = sign
        counts.append(flips)
    assert min(counts) >= 6
    assert disk_count(k) == disk_count(k * (1 + 2 * epsilon)) == 6
    assert disk_count(k / 2) == 1
    arc_width = arb(1) / 10**6
    margin = 2 / arb.pi() / 20 - 3000 * arc_width - 13000 * epsilon
    assert margin > arb('0.028')
    assert margin * (2 * arc_width).sqrt() > 500000 * epsilon
    print(f"{phase_bins} closed phase boxes, {positions + 1} wall samples")
    print(f"Certified half-circle changes {min(counts)} to {max(counts)}")
    print(f"Disk conormal series tail < {tail.upper().str(8)}")
    print("Strict eigenvalue counts: host = 6, half-radius disk = 1")
    print(f"Perturbed-wall arc margin > {margin.lower().str(8)}")


if __name__ == "__main__":
    main()
