"""Check one reporting radius and a finite Fourier exclusion for three contact models."""

from fractions import Fraction as F
from importlib import import_module
import json
from pathlib import Path
import sys

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder))
moment = import_module("326-contact-moment")
band = import_module("325-opposed-band")
trace = moment.w.trace
rim, interior, kappa = F(231, 100), F(1153, 500), F(201, 200)
cutoff = 32768


def check_models():
    rows = json.loads((folder / "323-native-columns.json").read_text())
    hankel = trace.bessel_rows(rim, 16)
    assert trace.abs2_bounds(hankel[1])[1] < F(11, 10)**2 * trace.abs2_bounds(hankel[0])[0]
    for row in rows:
        moment.work(row, reporting_radius=rim, kappa=kappa, reject_below=-5)
        reference = moment.flat_column(row)
        assert len(reference) == 17
        bound = 1 + rim
        for n, (z, radial) in enumerate(zip(reference, hankel)):
            coefficient = trace.usqrt(F(float(z.abs2().hi)))
            radial_upper = trace.usqrt(trace.abs2_bounds(radial)[1])
            bound += (1 if n == 0 else 2) * (1+n) * radial_upper * coefficient
        assert 7 * bound < 10000


def check_stability():
    band.check_band(interior)
    ratio = interior / rim
    n = cutoff+1
    assert ratio * (n+2) < n+1
    assert ratio**512 < F(5, 12) and cutoff == 64*512
    tail = 6 * 3 * 50000 * (1+n) * F(5, 12)**64
    error = F(7, 10**9) + tail
    assert error < F(1, 10**8)
    x = kappa*rim
    for order in (0, 1):
        j_lo = trace.j_interval(order, x)[0]
        next_hi = trace.j_interval(order+1, x)[1]
        assert j_lo > 0 and order/rim + kappa*next_hi/j_lo < 32*(1+order)
    # For n >= 2 the alternating series bounds kappa J_{n+1}/J_n by this.
    assert kappa*x / (2*(3-x*x/4)) < 1
    assert 1 + 2*rim*moment.TILT < 2
    # The two products defining work each use h on both factors.
    assert 4*(1+32)*error*(20000+error) < 1


if __name__ == "__main__":
    moment.w.wall.verify_constants()
    check_models()
    check_stability()
    print("At radius 2.31 all three reference works are below -5.")
    print("For native radius at most 2.305, the finite rim tolerance is 1e-9.")
