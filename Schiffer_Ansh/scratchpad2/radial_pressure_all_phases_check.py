"""Check projected disk pressure against every allowable radial angular order."""

from fractions import Fraction
from math import ceil

from flint import acb, arb, ctx

from disk_frequency_atlas_check import CUTOFF, as_arb, disk_data


def maximum_order(right):
    """Strict interlacing counts zeros of J_n up to the right endpoint."""
    hankel, _ = disk_data(str(right))
    order = ceil(right) + 1
    assert order + 1 < len(hankel)
    zeros = 0
    for degree in reversed(range(order + 1)):
        first = hankel[degree].real
        second = hankel[degree + 1].real
        assert (first > 0 or first < 0) and (second > 0 or second < 0)
        zeros += int((first > 0) != (second > 0))
        if zeros:
            return degree
    return 0


def disk_samples(left, right, cosine_grid):
    mid = (left + right) / 2
    k, a, b, half_width = map(as_arb, (mid, left, right, (right-left)/2))
    h_mid, coefficients = disk_data(str(mid))
    h_left, _ = disk_data(str(left))
    h_right, _ = disk_data(str(right))
    slopes = [coefficients[0] * h_mid[1] / h_mid[0]]
    for n in range(1, CUTOFF):
        slopes.append(coefficients[n] * (n/k - h_mid[n-1]/h_mid[n]))

    # Uniform second derivative and tail bounds from the disk frequency atlas.
    slope_ratios = [abs(h_left[1])/abs(h_right[0])]
    slope_ratios += [1+n/a for n in range(1, CUTOFF)]
    second = sum((1 if n == 0 else 2)/abs(h_right[n]) *
                 (2*u*u + u/a + 1+(n/a)**2) for n, u in enumerate(slope_ratios))
    gain = 2 * CUTOFF / b - 1
    assert gain > 1 and h_right[CUTOFF].imag < h_right[CUTOFF-1].imag < 0
    tail = 2/abs(h_right[CUTOFF].imag)/(1-1/gain)
    shared_error = second * half_width**2 / 2 + tail

    values = []
    for row in cosine_grid:
        value = sum(coefficient*c for coefficient, c in zip(coefficients, row))
        slope = sum(coefficient*c for coefficient, c in zip(slopes, row))
        error = shared_error + abs(slope)*half_width
        values.append((value, error))
    return values


def check_box(left, right, cosine_grid, rotations, phase_radius):
    target = maximum_order(right) + 1
    values = disk_samples(left, right, cosine_grid)
    samples = [(value, error + phase_radius*abs(value)) for value, error in values]
    for rotation in rotations:
        previous = 0
        changes = 0
        for value, error in samples:
            projected = (rotation * value).real
            current = 1 if projected > error else -1 if projected < -error else 0
            if current:
                if previous and previous != current:
                    changes += 1
                previous = current
        if changes < target:
            return False
    return True


def main():
    ctx.prec = 160
    theta_steps, phase_steps = 112, 48
    cosine_grid = [[(arb.pi()*j*n/theta_steps).cos() for n in range(CUTOFF)]
                   for j in range(theta_steps + 1)]
    rotations = [acb(0, arb.pi()*j/phase_steps).exp() for j in range(phase_steps)]
    phase_radius = arb.pi()/(2*phase_steps)
    pending = [(Fraction(j, 8), Fraction(j + 1, 8)) for j in range(56, 160)]
    leaves = 0
    narrowest = Fraction(1)
    while pending:
        left, right = pending.pop()
        if check_box(left, right, cosine_grid, rotations, phase_radius):
            leaves += 1
            narrowest = min(narrowest, right-left)
        else:
            assert right-left > Fraction(1, 256), f"unresolved interval {left} to {right}"
            middle = (left+right)/2
            pending.extend([(left, middle), (middle, right)])
    print(f"Certified [7,20] for every real phase in {leaves} frequency intervals.")
    print(f"Smallest interval width {narrowest}; {phase_steps} projective phase boxes.")


if __name__ == "__main__":
    main()
