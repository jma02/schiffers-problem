"""Four angular intensities exclude all quarter-turn symmetric soft rivals with kR <= 5.12."""

import importlib.util
from pathlib import Path
import sys


directory = Path(__file__).resolve().parent
scratch = next(p for p in (directory, *directory.parents)
               if (p / "gaussian-beam-certified-ovals.py").is_file())
helper_file = next(p for p in (
    directory / "oval-antipodal-circumradius.py",
    scratch / "oval-antipodal-circumradius.py",
    scratch / ".worktrees" / "radiation" / "oval-antipodal-circumradius.py",
) if p.is_file())
spec = importlib.util.spec_from_file_location("native_oval_guard", helper_file)
helper = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = helper
spec.loader.exec_module(helper)
cert = helper.cert
arb = helper.arb


def four_measured_moduli():
    curve = cert.ExactCurve(("0", "0"), "2",
                           ((".32", ".22"), (".16", ".85"), (".045", "-.41")))
    curve.geometry(2048, arb("1.50"), arb("2.53"), arb("2.78"))
    coefficients = cert.fit()
    sources = [arb(".9") * curve.frame(2*j*cert.PI/len(coefficients))[0]
               for j in range(len(coefficients))]
    assert sum(map(abs, coefficients)) < 600
    error = helper.unit_error(curve, coefficients, sources)
    assert error < arb(".139")
    samples = []
    for node in range(4):
        omega = cert.radial(node * cert.PI / 2)
        value = sum(b*cert.radial(-16*(s*omega.conjugate()).real)
                    for b, s in zip(coefficients, sources))
        samples.append(abs(value))
    return (samples[0] - sum(samples[1:])) / 4 - error


def centered_sector_upper(z, t):
    # Normalized J_3 has the following lower polynomial for all 0 <= x <= z.
    # Its derivative -1/4+s/20-s^2/240 is strictly negative for all real s.
    s = z*z/4
    assert 1-s/4+s*s/40-s**3/720 > 0
    assert z.bessel_j(2) > 0
    weight = arb(0)
    for n in range(2, 41, 4):
        j, y = z.bessel_j(n), z.bessel_y(n)
        assert j > 0 and t-y/j > 0
        weight += 2/(t-y/j)
    assert z.bessel_y(41) < z.bessel_y(40) < -1
    cutoff = 42
    first = (z/2)**cutoff/arb.fac_ui(cutoff)
    tail = 2*first/(1-z/(2*(cutoff+1)))
    return 4*(1+t*t).sqrt()*(weight+tail)


if __name__ == "__main__":
    lower = four_measured_moduli()
    upper = centered_sector_upper(arb("5.12"), arb(1000))
    print("Four directivity moduli, centered sector lower:", lower)
    print("Quarter-turn guard, centered sector upper:", upper)
    assert lower > arb("17.36") and upper < arb("17.21")
