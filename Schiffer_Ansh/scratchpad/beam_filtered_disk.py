"""One finite Gaussian receiver filter, tested against every star-shaped inner solid.

The core certificate shares the outer fit, geometry, and exact 96 receiver
directions with gaussian-beam-certified-ovals.py. The optional argument adds
an existing python-flint installation to the Python import path.
"""

from fractions import Fraction
import importlib.util
from math import factorial
from pathlib import Path
import sys

if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])

from flint import acb, arb


model_path = next(p/"gaussian-beam-certified-ovals.py"
                  for p in Path(__file__).resolve().parents
                  if (p/"gaussian-beam-certified-ovals.py").is_file())
sys.path.insert(0, str(model_path.parent))
spec = importlib.util.spec_from_file_location("certified_ovals", model_path)
model = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = model
spec.loader.exec_module(model)


def outer_residual(curve, coeff, sources):
    # See the strip proof in beam-finite-grid-and-hidden-geometries.md.
    u = arb(1)/32
    shift = arb("2.32")*(u.exp()-1)+arb(".16")*((2*u).exp()-1)
    shift += arb(".045")*((3*u).exp()-1)
    assert shift < arb(".089")
    real_part = 16*(arb(".15")-shift)
    individual = (16*shift).exp()*(2/(model.PI*real_part)).sqrt()
    strip_bound = (16*shift).exp()+sum(map(abs, coeff))*individual/4
    assert strip_bound < 520
    n = 1024
    square = arb(0)
    for j in range(n):
        z = curve.frame(2*j*model.PI/n)[0]
        res = model.radial(16*z.real)
        for a, s in zip(coeff, sources):
            kr = 16*abs(z-s)
            res -= a*acb(-kr.bessel_y(0), kr.bessel_j(0))/4
        square += abs(res)**2
    rms = (square/n+2*strip_bound**2/((n*u).exp()-1)).sqrt()
    return rms*model.pressure_constant(arb("2.78"), arb("1.50"), arb("2.53"))


def filter_weights(focus, center):
    n = 96
    omega = [model.radial(2*j*model.PI/n) for j in range(n)]
    raw = [(36*(w.real-1)).exp() for w in omega]
    normalizer = sum(raw)
    modulated = [r/normalizer*model.radial(16*((focus-center)*w.conjugate()).real)
                 for w, r in zip(omega, raw)]
    indices = range(34, 43)
    fourier = {m: sum(a*w.conjugate()**m for a, w in zip(modulated, omega))
               for m in indices}
    weights = [sum(fourier[m]*w**m for m in indices)/n for w in omega]
    return omega, weights, sum(map(abs, fourier.values()))


def bessel_tail(n):
    # Real-axis Sonine bound in B(c,1), including both signs of the integer.
    return Fraction(2*8**n, factorial(n))/(1-Fraction(8, n+1))


def main():
    outer = model.ExactCurve(("0","0"),"2", ((".32",".22"),(".16",".85"),(".045","-.41")))
    outer.geometry(2048, arb("1.50"), arb("2.53"), arb("2.78"))
    center = acb(arb(".10"), arb("-.57"))
    focus = outer.frame(arb("2.12"))[0]
    coeff = model.fit()
    sources = [arb(".9")*outer.frame(2*j*model.PI/len(coeff))[0]
               for j in range(len(coeff))]
    assert sum(map(abs, coeff)) < 600
    error_unit = outer_residual(outer, coeff, sources)
    omega, weights, sum_modes = filter_weights(focus, center)
    sum_weights = sum(map(abs, weights))
    fit_reading = sum(a*sum(w*model.radial(-16*((z-center)*o.conjugate()).real)
                              for o, w in zip(omega, weights))
                      for z, a in zip(sources, coeff))
    lo = abs(fit_reading)-sum_weights*error_unit
    print("Filtered fit amplitude, receiver l1, sum of modal amplitudes",
          abs(fit_reading), sum_weights, sum_modes)
    print("One receiver residual budget and certified outer amplitude lower bound",
          error_unit, lo)
    assert sum_modes < arb("5.43") and lo > 7
    beam = bessel_tail(34)
    derivative = 16*bessel_tail(33)
    integral = 140*arb("1.065")*sum_modes
    bound = integral*(160*arb(beam.numerator)/beam.denominator
                      +15*arb(derivative.numerator)/derivative.denominator)
    print("Uniform inner observable upper bound", bound)
    assert bound < arb(".05") and lo-bound > arb("6.9")


if __name__ == "__main__":
    main()
