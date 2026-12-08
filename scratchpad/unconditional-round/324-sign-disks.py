"""Check the rational margins for the peak disks and their center separations."""

from fractions import Fraction as F
from math import factorial

delta = F(1, 10000)
inner = F(2, 5)
outer = F(9, 10)
pressure_drop = F(31, 32)
pi_upper = F(22, 7)
log_parameter = (outer - inner) / (outer + inner)
log_lower = 2 * sum(log_parameter**j / j for j in (1, 3, 5))
assert 3 * (delta + outer**2 / 4) < pressure_drop
deficit_factor = 1 + 4 * delta / inner**2
lower_energy = (8 * pressure_drop**3 / (9 * pi_upper * deficit_factor)
                * ((2 * log_lower - 1) / inner**2 + 1 / outer**2))
upper_energy = pi_upper * (2 * delta + outer**2 / 2)
assert lower_energy > F(131, 100) > F(128, 100) > upper_energy
print(f"Weighted energies: lower {float(lower_energy):.6f}, upper {float(upper_energy):.6f}")

# At k^2 t = 1/8, the two-Gaussian maximum integrates to 2 Phi(k d).
distance = F(59, 50)
gaussian_integral_upper = sum((-1)**j * distance**(2*j + 1)
                              / (2**j * factorial(j) * (2*j + 1)) for j in range(5))
sqrt_two_pi_lower = F(2505, 1000)
assert sqrt_two_pi_lower**2 < 2 * F(314, 100)
cdf_upper = F(1, 2) + gaussian_integral_upper / sqrt_two_pi_lower
peak_lower = (1 - delta) * sum((-F(1, 8))**j / factorial(j) for j in range(4))
assert cdf_upper < F(8814, 10000) < F(8823, 10000) < peak_lower
print(f"At k d = 1.18: Gaussian CDF < {float(cdf_upper):.6f}, peak > {float(peak_lower):.6f}")

# Compare the possible mass deficit with the geometric overlap in the plane.
radius = F(23, 20)
h = F(131, 100) / (2 * radius)
angle_lower = F(964, 1000)
cos_lower = sum((-1)**j * angle_lower**(2*j) / factorial(2*j) for j in range(4))
assert cos_lower > h
product_upper = F(469, 1000)
assert h**2 * (1 - h**2) < product_upper**2
overlap_lower = 2 * (angle_lower - product_upper) / pi_upper
mean_lower = 1 - radius**2/8 + radius**4/192 - radius**6/9216
overlap_allowed = 2 * (1 - (1 - delta) * mean_lower)
assert overlap_allowed < F(314, 1000) < F(315, 1000) <= overlap_lower
print(f"At k d = 1.31: overlap > {float(overlap_lower):.6f}, allowed < {float(overlap_allowed):.6f}")
