from fractions import Fraction as F
from math import factorial


def threshold_certificate():
    t = F(1, 6)
    kappa = F(119, 400)
    log_bound = F(224, 125)
    level_bound = F(1953, 1000)
    assert sum(log_bound**j / factorial(j) for j in range(15)) > 6
    assert log_bound * (log_bound + F(1, 3)) < level_bound**2
    A = (
        2 * t
        + 2 * kappa * level_bound
        + kappa**2 / 3 * (3 / (2 * t) - 2 + t / 2)
    ) / (1 - t)
    b = (
        kappa * (1 + t)
        + kappa**2 * (level_bound + log_bound - (1 - t) / 2)
    ) / (1 - t)
    upper = kappa * (1 + A) / (1 - b)
    assert b < F(771, 1000)
    assert upper < F(394, 100)
    # Archimedes' elementary lower bound pi > 223/71.
    assert (F(394, 100) / F(223, 71)) ** 3 < 2
    print(f"kappa={kappa}, b<{float(b):.9f}, k*||q||/(4*pi)<{float(upper):.9f}")


if __name__ == "__main__":
    threshold_certificate()
