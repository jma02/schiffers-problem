"""Rigorous finite multipole check for one-point soft/hard discrimination."""
from pathlib import Path
import sys

for parent in Path(__file__).resolve().parents:
    bundled = parent / ".publication" / "beam-validation-deps"
    if bundled.is_dir():
        sys.path.insert(0, str(bundled))
        break

from flint import arb, ctx


def certificate(soft, hard):
    s, x = arb(soft), arb(hard)
    cot_s, cot_x = s.cos()/s.sin(), x.cos()/x.sin()
    tested = []
    for ell in range(100):
        mass, coefficient = arb(1), cot_x
        for m in range(1, ell+1):
            mass *= (ell+m)*(ell-m+1)*(2*m-1)/(2*m*x*x)
            coefficient += mass * (cot_x+m/x)
        tested.append(coefficient)
        if coefficient >= 0:
            # -P'_ell/(2P_ell) increases with ell. All omitted coefficients
            # are nonnegative. Keep zero too so the printed lower bound
            # remains valid when the first tested coefficient is positive.
            certified = min([arb(0), *tested], key=lambda a: float(a.lower()))
            margin = cot_s + certified.lower()
            assert cot_s > 0 and all(cot_s+b > 0 for b in tested)
            worst = min(range(len(tested)), key=lambda j: float(tested[j].lower()))
            print(soft, hard, "last", ell, "worst", worst, "margin", margin)
            return
    raise ValueError("Spectral stopping criterion not reached")


if __name__ == "__main__":
    ctx.prec = 128
    certificate("1.042","2.084")
    certificate(".78","2.25")
    certificate(".26","2.5")
