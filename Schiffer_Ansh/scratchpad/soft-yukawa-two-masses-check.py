from fractions import Fraction as F
from math import factorial


def log_lower(x):
    """Lower bound for log(x) at rational x >= 1."""
    y = (x - 1) / (x + 1)
    assert 0 <= y < 1
    return 2 * sum(y ** (2 * j + 1) / (2 * j + 1) for j in range(12))


def check_kernel():
    g = F("1.0972")
    lo, hi = F("0.6321017"), F("0.6321018")
    derivative = lambda y: 2 * y**2 - 3 * y + g
    assert derivative(lo) > 0 > derivative(hi)
    assert hi < F(3, 4)
    # The derivative of g*u - (1-exp(-u))*(2-exp(-u)) is the
    # quadratic above at y=exp(-u). The smaller root is the internal
    # minimum; at u=0 the deficit is zero, and it grows at infinity.
    assert g * log_lower(1 / hi) > (1 - lo) * (2 - lo)


def check_radius():
    kappa = F("0.373")
    z = 2 * kappa
    L = 1 + z + z**2 / 3
    M = F("2.03211")
    assert M * log_lower(M) > z * L
    Q_low = F("3.956")
    assert F("1.2599") ** 3 < 2
    assert F("1.2599") * F(223, 71) > Q_low
    t = kappa / Q_low
    D = 1 - F("1.0972") * kappa * L
    assert D > 0
    u = kappa * L / (M * t)
    exp_lower = sum((-u) ** j / factorial(j) for j in range(32))
    assert 0 < exp_lower < 1
    amplitude = M * t * (2 - exp_lower) / D
    scalar = F("1.08341")
    wall_error = F("0.4685") + 2 * scalar * (kappa - F("0.360611"))
    objective = scalar * t + wall_error * amplitude
    assert objective < F("0.999")
    print(f"kappa={kappa}, trace ratio<{float(amplitude):.8f}, "
          f"scattered modulus<{float(objective):.8f}")


if __name__ == "__main__":
    check_kernel()
    check_radius()
