"""Check the exact measured angular mean for nested four-dimensional balls."""
from pathlib import Path
import sys

try:
    from flint import acb, arb, ctx
except ImportError:
    root = next(p for p in Path(__file__).resolve().parents if (p / ".publication").is_dir())
    sys.path.insert(0, str(root / ".publication" / "beam-validation-deps"))
    from flint import acb, arb, ctx


def normalized_mean(z):
    regular = z.bessel_j(1)
    outgoing = acb(regular, z.bessel_y(1))
    return 4 * regular / (acb(0, 1) * arb.pi() * z**2 * outgoing)


def main():
    ctx.prec = 480
    for b in (arb(1) / 2, 1 - arb("1e-16"), arb("1e-8")):
        coefficient = (1 + b**2) / 2
        for digits in (4, 12, 24):
            t = arb(10)**(-digits)
            logarithm = (1 / t).log()
            raw = (normalized_mean(t) - b**2 * normalized_mean(b*t)) / (1-b**2)
            shifted = raw * (1+t**2*logarithm/2) * (1+b**2*t**2*logarithm/2)
            scaled_loss = (1 - raw.real) / (t**2 * logarithm)
            residual = abs(shifted-1) / t**2
            assert abs(scaled_loss - coefficient) < 2 / logarithm
            assert residual < 2
            print(
                f"b={b.str(20)}  t=1e-{digits}  "
                f"loss / (t² log)={float(scaled_loss):.8f}  "
                f"limit={float(coefficient):.8f}  normalized residual={float(residual):.8f}"
            )


if __name__ == "__main__":
    main()
