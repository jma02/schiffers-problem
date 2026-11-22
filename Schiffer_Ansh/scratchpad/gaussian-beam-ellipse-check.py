"""Evaluate the elementary upper/lower bounds in the Gaussian receiver proof."""

import math


f = 100_000.0
t = 40 / f**2
u_min = math.log(3) / 2
u_max = u_min + 2 * math.pi / f
aspect_min = 1 / math.tanh(u_max)
outer_radius = f * math.cosh(u_max)
star_cosine = 0.8
outer_l1 = 2 * math.pi / star_cosine**2 * math.sqrt(1 + 6 * outer_radius**2)
lambda_max = (1 + math.pi**2 / 4) * f
lower_true = 4 * math.exp(-t * lambda_max) - f**2 * t**2 * outer_l1

halfwidth = 6.0
center = f / 2
trace = (math.exp(-t * (center - halfwidth)**2)
         + (center + halfwidth) * 4 / (3 * math.sqrt(math.pi)) * t**1.5
         + halfwidth * t)
upper_rival = 2 * math.pi / 0.5**2 * math.sqrt(1 + 6 * halfwidth**2) * trace

print(f"Minimum aspect ratio:        {aspect_min:.10f}")
print(f"True conormal L¹ upper:      {outer_l1:.4f}")
print(f"True Gaussian pairing lower: {lower_true:.9f}")
print(f"Trial beam trace upper:      {trace:.12f}")
print(f"Rival pairing upper:         {upper_rival:.9f}")

assert aspect_min > 1.9997 and outer_l1 < 28 * f
assert lower_true > 3.54 and upper_rival < 0.018
