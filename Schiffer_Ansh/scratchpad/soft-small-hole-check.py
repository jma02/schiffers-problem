"""Round inner-hole checks for the logarithmic scales in the nested-pair proof."""

import math

EULER_GAMMA = 0.5772156649015328606


def bessel_zero_order(x):
    """J0, Y0 and their first derivatives from their convergent series."""
    term = 1.0
    harmonic = 0.0
    j = 1.0
    dj = 0.0
    correction = 0.0
    dcorrection = 0.0
    for n in range(1, 55):
        term *= -(x / (2.0 * n)) ** 2
        harmonic += 1.0 / n
        derivative = (2.0 * n / x) * term
        j += term
        dj += derivative
        correction -= harmonic * term
        dcorrection -= harmonic * derivative
    log_term = math.log(x / 2.0) + EULER_GAMMA
    scale = 2.0 / math.pi
    y = scale * (log_term * j + correction)
    dy = scale * (j / x + log_term * dj + dcorrection)
    return j, y, dj, dy


def root(function, lo, hi):
    left_value = function(lo)
    assert left_value * function(hi) < 0.0
    for _ in range(60):
        mid = (lo + hi) / 2.0
        if function(mid) * left_value > 0.0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def radial_metrics(log_scale):
    t = math.exp(-log_scale)
    j, y, dj, dy = bessel_zero_order(t)
    hankel = complex(j, y)
    coeff = -j / hankel
    derivative = -(dj * hankel - j * complex(dj, dy)) / (hankel * hankel)

    def annular_determinant(freq):
        outer_j, outer_y, _, _ = bessel_zero_order(freq)
        inner_j, inner_y, _, _ = bessel_zero_order(t * freq)
        return outer_j * inner_y - outer_y * inner_j

    freq = root(annular_determinant, 2.39, 3.5)
    j, y, dj, dy = bessel_zero_order(freq)
    jt, yt, djt, dyt = bessel_zero_order(t * freq)
    dt = freq * (j * dyt - y * djt)
    df = dj * yt - dy * jt + t * (j * dyt - y * djt)
    eigenvalue_derivative = -2.0 * freq * dt / df
    inner_conormal = freq * (djt - jt * dyt / yt)
    return (
        log_scale * abs(coeff),
        t * log_scale**2 * abs(derivative),
        t * log_scale * abs(inner_conormal),
        t * log_scale**2 * eigenvalue_derivative,
    )


def main():
    disk_freq = root(lambda x: bessel_zero_order(x)[0], 2.39, 2.42)
    _, _, disk_derivative, _ = bessel_zero_order(disk_freq)
    limits = (math.pi / 2.0, math.pi / 2.0, 1.0, 2.0 / disk_derivative**2)
    print("log(1/t)  |log t| |A|   t log^2t |A'|  t|log t||u_r|   t log^2t lambda'")
    errors = []
    for log_scale in (4, 8, 16, 32, 64, 128, 256):
        observed = radial_metrics(log_scale)
        print(f"{log_scale:8d}  " + "  ".join(f"{x:13.8f}" for x in observed))
        errors.append(max(abs(x / target - 1.0) for x, target in zip(observed, limits)))
    print("   limit  " + "  ".join(f"{x:13.8f}" for x in limits))
    assert all(b < a for a, b in zip(errors, errors[1:]))
    assert errors[-1] < 0.015


if __name__ == "__main__":
    main()
