"""Exact pencil-and-paper bounds for the two-patch example in 243."""

from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path


def verify():
    # Archimedes' elementary strict bounds on pi.
    pi_low, pi_high = F(314, 100), F(22, 7)
    scale = 1 + F(1, 10**14)
    alpha2_low, alpha2_high = (pi_low / 10)**2, (pi_high / 10)**2
    beta2_low = 1 - alpha2_high
    beta_low = F(9, 10)
    assert beta2_low > (beta_low * scale)**2
    assert 5 * pi_high / beta_low * scale**2 < 25
    assert pi_low - F(1, 4) > F(2367, 1000)
    assert 4 * alpha2_high + (1 - alpha2_low) / 4 < 1
    fourth_lower = min(9 * alpha2_low + beta2_low / 4,
                       4 * alpha2_low + beta2_low,
                       alpha2_low + 9 * beta2_low / 4) / scale**2
    assert fourth_lower > F(11, 10)
    d = 1 - 1 / scale**2
    b = F(1, 2_000_000)  # strict upper bound
    assert 0 < d < F(2, 10**14) and d / (fourth_lower - 1) < b**2

    # On the positive box the trigonometric factors have fixed signs.
    assert 1 - (pi_high / 10 * (pi_high + F(1, 4)))**2 / 2 > F(2, 5)
    assert 1 - F(1, 4)**2 / 2 > F(9, 10)
    t = beta_low / 4
    assert (t - t**3 / 6) / 4 > F(1, 20)
    moment = F(1, 2) * F(1, 5) * F(2, 5) * F(9, 10) * F(1, 20)
    box_area = F(3, 8)
    assert moment == F(9, 5000)
    assert moment**2 / box_area > b**2
    joint_penalty = F(1, 60_000)
    assert 2 * moment**2 / box_area > joint_penalty

    # The bump is the tensor product of (1-t^2)_+^3 at scale 1/8.
    eta_norm = F(1, 4)
    q_eta_upper = F(2 * (8 * 6)**2, 16)
    operator_norm = F(2 * 8**2 * 30 + 1, 4)
    derivative_low = F(1, 5) * F(2, 5) * beta_low
    interface_low = derivative_low * F(27, 64) / 8
    k_lower = F(3, 1000)
    assert interface_low - b * operator_norm > k_lower
    step = F(1, 100_000)
    gamma = F(3, 10**8)
    numerator = 2 * step * k_lower - step**2 * q_eta_upper
    assert numerator / (1 + b**2 + step * eta_norm)**2 > gamma
    root_upper = F(1, 1000)
    assert d < gamma * root_upper**2
    assert (b + root_upper)**2 < joint_penalty

    walls = json.loads(Path(__file__).with_name("229-axial-polygon.json").read_text())
    assert len(walls) == 40
    for row in walls:
        nx, ny, offset = map(F, row)
        assert offset > 0 and offset**2 > F(87, 25)**2 * (nx**2 + ny**2)
    # The strip may have any length. Certify j_1,1 > 3.83: J_2 is positive
    # on this interval, so J_1(x)/x decreases to a positive right endpoint.
    j_lower = F(383, 100)
    z = j_lower**2 / 4
    assert 1 - z / 3 + z**2 / 24 - z**3 / 360 > 0
    assert F(1, 12)**2 - 4 * F(1, 120) * F(1, 3) < 0
    assert sum((-z)**n / (factorial(n) * factorial(n + 1)) for n in range(8)) > 0
    radius = F(19, 5)
    rho, ell, halfwidth = F(1, 1000), F(1, 50), F(1, 750)
    cutoff_radius = radius + rho + ell
    assert (radius + rho)**2 > radius**2 + halfwidth**2
    cutoff_bound = (1 + (halfwidth / ell)**2) / (1 - (2 * halfwidth / pi_low)**2)
    assert cutoff_bound < (j_lower / cutoff_radius)**2
    print("Disk of radius 3.8 joined to any axial strip of half-width 1/750 has at most one level through one.")
    print("40 upper walls clear radius 3.48.")
    print("At dilation 1+10^-14: fourth eigenvalue > 1.1, b < 5e-7, Gamma > 3e-8.")
    print("Common-phase norm > sqrt(1/60000); allowed norm < 0.0010005.")


if __name__ == "__main__":
    verify()
