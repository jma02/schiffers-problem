"""Certify a simple translated spatial zero of the actual 96-angle k=16 bank."""

import sys
from pathlib import Path

for parent in Path(__file__).resolve().parents:
    dependencies = parent / ".publication" / "beam-validation-deps"
    if dependencies.is_dir():
        sys.path.insert(0, str(dependencies))
        break

from flint import arb, ctx

ctx.prec = 112
angles = [2 * arb.pi() * j / 96 for j in range(96)]
directions = [(angle.cos(), angle.sin()) for angle in angles]
weights = [(36 * (x - 1)).exp() for x, y in directions]
total_weight = sum(weights)


def weighted(function):
    return sum(w * function(x, y) for w, (x, y) in zip(weights, directions)) / total_weight


lower = arb("206.05")
upper = arb("206.06")
interval = lower.union(upper)
left = weighted(lambda x, y: (lower * y).cos())
right = weighted(lambda x, y: (upper * y).cos())
transverse_derivative = weighted(lambda x, y: -y * (interval * y).sin())
axial_imag_derivative = weighted(lambda x, y: (1 - x) * (interval * y).cos())
print("Endpoint real parts", left, right)
print("Transverse real and axial imaginary derivatives", transverse_derivative, axial_imag_derivative)
assert left > arb(".00024") and right < -arb(".00034")
assert transverse_derivative < -arb(".058")
assert axial_imag_derivative < -arb(".010")
