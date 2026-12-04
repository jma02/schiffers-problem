"""Validate the constants for a continuous single-aperture discriminator.

Python 3 plus python-flint. Norms and Fourier coefficients use dtheta/(2 pi).
"""

import sys
from pathlib import Path

try:
    from flint import acb, arb, ctx
except ModuleNotFoundError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / ".publication"
                           / "beam-validation-deps"))
    from flint import acb, arb, ctx


def certify():
    ctx.prec = 128
    k, radius, core = arb("6.3"), arb("0.55"), arb("0.501")
    z, log_depth = k * radius, arb("0.09")
    assert (radius / core).log() > log_depth
    assert 1 / (radius / core).log() < 11
    # The prior certified j_{1,1}>3.8, the second radius-one disk mode.
    assert (arb("3.8") / radius)**2 - k**2 > 8
    assert (k**2 + 8) * radius**2 < 15
    regular_norm = (k**2 * (1 + k**2 / 8)).max(k**2 + 8) * radius**2 / 2
    assert regular_norm < 36

    def hankel(n):
        return acb(z.bessel_j(n), z.bessel_y(n))

    flux_squared = sum((1 if n == 0 else 2) / abs(hankel(n))**2 for n in range(8))
    assert z.bessel_y(8) < z.bessel_y(7) < -1
    assert 16 / z - 1 > 3
    flux_squared += 2 / z.bessel_y(8)**2 / (1 - arb(1) / 9)
    flux = 2 / arb.pi() * flux_squared.sqrt()
    assert flux < 4 and abs(z * hankel(1) / hankel(0)) < 4

    def conormal_term(n):
        a = n * log_depth / 2
        return a / a.sinh()

    conormal_squared = arb(15) + 2 * sum(conormal_term(n)**2 for n in range(8, 200))
    ratio = (arb(201) / 200) * (-log_depth / 2).exp()
    conormal_squared += 2 * conormal_term(200)**2 / (1 - ratio**2)
    assert conormal_squared.sqrt() < 9

    # Bounds in the trace inequality in the note.
    pole_constant = 11 + 36 + 4
    quadratic = 4 + 36 + 9 * pole_constant
    linear = 4 * (1 + 9)
    assert quadratic + linear // 2 < 550 and linear // 2 < 25
    # Low modes through 1200 and the reciprocal-Hankel decay above them.
    cutoff, order = 1200, 1204
    assert 2 * cutoff / z - 1 > 600
    assert arb(32) / arb(600)**(order + 1 - cutoff) < arb("0.00000001")
    half_width = arb("0.4")
    cot = 1 / (half_width / 2).tan()
    leakage = (8 / arb.pi() * (cot + cot**3 / 3)).sqrt() / order
    kernel_norm = (arb(8) * order / 3 + arb(1) / (3 * order)).sqrt()
    weight_norm = 4 * kernel_norm + 2 * arb("10.75")
    assert leakage < arb("0.008887") and weight_norm < 249

    # Independent inputs from buried_aperture_guard_check and
    # buried_aperture_weight_check: .95 disk gap, .36634 matched-weight
    # error, 10.75 disk norm, 1e-6 disk tail after order 14.
    gap = arb("0.95")
    tail_factor = arb("0.00000001")
    slope_loss = 2 * arb("0.36634") + 4 * leakage + 4 * tail_factor
    constant_loss = 4 * tail_factor * (1 + arb("10.75")) + 4 * arb("0.000001")
    assert 2 * gap > slope_loss
    rival_gap = gap * (gap - slope_loss) - constant_loss - weight_norm * arb("0.000001")
    host_error = weight_norm * (arb("0.000015") + arb("0.000001"))
    noise = weight_norm * arb("0.0003")
    assert rival_gap > arb("0.172") and host_error < arb("0.004")
    assert host_error + noise < arb("0.085") < rival_gap - noise
    print(f"Regular operator < {regular_norm.upper().str(10)}, load < {flux.upper().str(10)}")
    print(f"Normalized ground conormal < {conormal_squared.sqrt().upper().str(10)}")
    print(f"Window tail norm < {leakage.upper().str(10)}, receiver norm < {weight_norm.upper().str(10)}")
    print(f"Rival reading > {rival_gap.lower().str(10)}, true absolute reading < {host_error.upper().str(10)}")
    print(f"Noise effect < {noise.upper().str(10)}")

    # Sharp high reporting cutoff. For n>=8 use W_n(t)>=sinh((n-1)t)/(n-1).
    stronger_tail = sum(2 * (n * log_depth / (n * log_depth).sinh())**2
                        for n in range(60, 200))
    ratio = (arb(201) / 200) * (-log_depth).exp()
    stronger_tail += 2 * (200 * log_depth / (200 * log_depth).sinh())**2 / (1 - ratio**2)
    assert stronger_tail.sqrt() < arb("0.19")
    remain = 60 - 40 - 51 * arb("0.19")
    assert (60 + 459) / remain < 51 and (36 + 4 + 4 * arb("0.19")) / remain < 4
    assert 120 / z - 1 > 30 and arb(8 * 102) / arb(30)**9 < tail_factor

    # The sharp forward weight uses the Fejer-20 envelope twice. All mode
    # coefficients have integer numerators with common denominator 20^4.
    width = 20
    fejer = {j: width - abs(j) for j in range(1 - width, width)}
    envelope = {r: sum(a * fejer.get(r - j, 0) for j, a in fejer.items())
                for r in range(2 - 2 * width, 2 * width - 1)}
    degree = 68 + 2 * width - 2
    coeffs = {l: sum(a for r, a in envelope.items() if abs(l - r) <= degree)
              for l in range(-degree - 2 * width + 2, degree + 2 * width - 1)}
    assert all(coeffs[n] == width**4 for n in range(-68, 69))
    sharp_norm = arb(sum(c**2 for c in coeffs.values())).sqrt() / width**4
    sharp_leakage = (2 / arb.pi() * (cot + 4 * cot**3 / 3 + 6 * cot**5 / 5
                         + 4 * cot**7 / 7 + cot**9 / 9)).sqrt() / width**4
    assert sharp_norm < arb("14.14") and sharp_leakage < arb("0.002426")
    # Native forward imaginary part is -4 sum_{n in Z} (J_n/|H_n|)^2.
    forward_im = -4 * sum((1 if n == 0 else 2) *
                          (k.bessel_j(n) / abs(acb(k.bessel_j(n), k.bessel_y(n))))**2
                          for n in range(15))
    assert forward_im < arb("-28.84")
    near_forward_error = 39 * (1 - ((half_width.cos() - 1) / 500).exp()) + arb("0.000001")
    cross_bound = forward_im + arb("0.000001") + sharp_norm * near_forward_error
    cross_bound += sharp_leakage * arb("10.75")
    assert cross_bound < arb("-28.7")
    sharp_weight_norm = (16 * sharp_norm**2 + 4 * arb("10.75")**2 + 16 * cross_bound).sqrt()
    assert sharp_weight_norm < 57
    slope_loss = 2 * arb("0.36634") + 4 * sharp_leakage + 4 * tail_factor
    sharp_gap = gap * (gap - slope_loss) - constant_loss - sharp_weight_norm * arb("0.000001")
    sharp_true = sharp_weight_norm * arb("0.000016")
    sharp_noise = sharp_weight_norm * arb("0.0017")
    assert sharp_gap > arb("0.197") and sharp_true < arb("0.001")
    assert sharp_true + sharp_noise < arb("0.099") < sharp_gap - sharp_noise
    print(f"Order-68 trace conormal tail < {stronger_tail.sqrt().upper().str(10)} (above order 60)")
    print(f"Degree-144 finite-window receiver norm < {sharp_weight_norm.upper().str(10)}")
    print(f"Rival > {sharp_gap.lower().str(10)}, true absolute < {sharp_true.upper().str(10)}")
    print(f"Noise 0.0017 changes the reading by < {sharp_noise.upper().str(10)}")


if __name__ == "__main__":
    certify()
