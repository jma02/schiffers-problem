"""Compare two sharp orders of the squared stream-level defect at Neumann circles."""

import math

from hard_vortex_escape_disk import J, Y


def derivative(bessel, m, x):
    return (bessel(m - 1, x) - bessel(m + 1, x)) / 2


def run(m=2):
    y_weight = derivative(Y, m, m)
    j_weight = derivative(J, m, m)

    def radial_prime(r):
        return y_weight * derivative(J, m, r) - j_weight * derivative(Y, m, r)

    def defect(r):
        return 8 * math.pi * m * radial_prime(r) ** 2

    left = m + 0.01
    right = left + 0.1
    while radial_prime(left) * radial_prime(right) > 0:
        left = right
        right += 0.1
    for _ in range(55):
        middle = (left + right) / 2
        if radial_prime(left) * radial_prime(middle) <= 0:
            right = middle
        else:
            left = middle
    for root in [m, (left + right) / 2]:
        print(f"radial wall at {root:.12g}")
        for step in [0.1, 0.05, 0.025, 0.0125, 0.00625]:
            value = defect(root + step)
            ratio = value / defect(root + step / 2)
            print(f"  h={step:g}   H={value:.10g}   H(h)/H(h/2)={ratio:.8f}")


if __name__ == "__main__":
    run()
