"""Exact 3D barrier monopole at fixed k, using only radial sine functions."""

import cmath
import math


def evaluate(radius, k, gap):
    a = radius - gap
    strength = gap**-4
    beta = -k / math.tan(k * gap)
    cot_inner = (beta - strength) / k
    phase_offset = math.atan(1 / cot_inner)
    length = (math.pi + phase_offset) / k
    inner = a - length
    v_a = -cmath.exp(-1j * k * radius) * math.sin(k * gap) / k
    amplitude = -v_a / math.sin(phase_offset)
    squared_sine_integral = length / 2 - math.sin(2 * phase_offset) / (4 * k)
    hidden_mass = 4 * math.pi * abs(amplitude) ** 2 * squared_sine_integral
    slope_inner = cot_inner - k * length * (1 + cot_inner**2)
    slope_outer = beta / k + k * gap * (1 + (beta / k) ** 2)
    slope_far = abs((slope_inner - slope_outer) * v_a / (1j * k - beta))
    mix_integral = (length * math.cos(k * inner) / 2
                    - math.sin(phase_offset) * math.cos(phase_offset + k * inner)
                    / (2 * k))
    # The rest of the compactly supported radial-field difference is the
    # analytically continued Dirichlet monopole on a < r < R.
    outer_mix = (gap * math.cos(k * radius) / 2
                 - math.sin(k * gap) * math.cos(k * (radius - gap)) / (2 * k))
    fourier_value = 4 * math.pi / k * (
        amplitude * mix_integral + cmath.exp(-1j * k * radius) * outer_mix / k
    )
    return hidden_mass, slope_far, 2 * k * abs(fourier_value)


if __name__ == "__main__":
    for radius in (5.0, 1.5 * math.pi):
        print(f"k=1, R={radius:.8f}")
        print("gap          monopole mass     frequency slope    frozen-source slope")
        for gap in (0.2, 0.1, 0.05, 0.025):
            mass, slope, frozen = evaluate(radius, 1, gap)
            print(f"{gap:<8.3f}    {mass:13.5e}      {slope:13.5e}      {frozen:13.5e}")
