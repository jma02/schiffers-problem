"""Rational checks for native-disk leakage and the comparison illumination."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

trace = run_path(str(Path(__file__).with_name("162-trace.py")))
j = trace["j_interval"]
from disk_equator import I, PI


def leakage_constants():
    a = F(23, 10)
    low_zero = F(24048, 10000)
    # J1(x)>0 up to sqrt(8) by the first two terms, hence J0 decreases.
    assert low_zero**2 < 8 and j(0, low_zero)[0] > 0
    both_signs = PI[0] * (2 * low_zero**2 - a**2)
    one_sign = PI[0] * (low_zero**2 - a**2)
    assert both_signs > F("19.7170") and one_sign > F("1.5490")
    print(f"Exterior pocket area > {float(both_signs):.5f} in total and > {float(one_sign):.5f} for each sign (rounded).")

    for order, t, q in [(0, F(467, 200), F(15)), (1, F(57, 20), F(7, 8))]:
        j0, j1 = I(*j(0, t)), I(*j(1, t))
        if order == 0:
            assert t < low_zero
            robin = -t * j1 + a*q*j0
        else:
            # J2>0 up to t by its first two terms, so J1(x)/x decreases.
            assert t**2 < 12 and j1.lo > 0
            robin = t*j0 + (a*q - F(1, 2))*j1
        assert robin.lo > 0
        energy = (t/a)**2
        bound = (energy-1)/(energy+q*q)
        expected = [F(6489, 47828089), F(18128, 77905)][order]
        assert bound == expected
        print(f"Angular order {order}: positive Robin test; exterior mass fraction >= {bound}.")


def comparison_incident():
    rows = trace["bessel_rows"]
    inner_j, inner_y = map(lambda v: I(*v), rows(F(1, 10), 1)[1])
    signs = []
    for r in (F(19, 5), F(4)):
        jr, yr = map(lambda v: I(*v), rows(r, 1)[1])
        value = jr*inner_y - yr*inner_j
        assert value.lo*value.hi > 0
        signs.append(value.lo > 0)
    assert signs[0] != signs[1]
    # No modes at 1 or below for angular orders >=4 on B_4. Descend
    # by consecutive-order interlacing and the parity of the zero count.
    zeros = count = 0
    for order in reversed(range(4)):
        lo, hi = j(order, F(4))
        assert lo*hi > 0
        if (zeros % 2 == 0) != (lo > 0):
            zeros += 1
        count += zeros * (1 if order == 0 else 2)
    assert count == 3
    print("Matched cylindrical illumination has an outer wall in (3.8,4); its annulus has exactly three modes through one.")


if __name__ == "__main__":
    trace["verify_constants"]()
    leakage_constants()
    comparison_incident()
