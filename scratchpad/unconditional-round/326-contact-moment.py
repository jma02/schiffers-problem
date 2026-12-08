"""Reject the three 323 third-order flat-contact columns with one weighted rim test."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from math import ceil, factorial
from pathlib import Path

import numpy as np

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
source = import_module("278-columns")
old = source.old
w, Iv, Cx, const = source.w, source.Iv, source.Cx, source.const
TILT = F(2, 25)
KAPPA = F(628, 625)
CUTOFF = 20


def flat_column(row):
    """Enclose the same optical-root interval and contact solve as 278-columns."""
    axial = old.CAP + F(row["gap"])
    assert F(float(axial)) == axial
    free = [Cx(const(F(u, 2**75)), const(F(v, 2**75))) for u, v in row["free"]]
    free[0] = free[0] + Iv(-2**-29, 2**-29)
    order = len(free) + 1
    modes = [v[0] for v in old.joint.extended.extended_hankel(np.array([float(axial)]), order + 1)]
    radial = [-modes[1], *[(modes[n - 1] - modes[n + 1]) * 0.5 for n in range(1, order + 1)]]
    weight = [1] + [2] * order
    value = [weight[n] * modes[n] for n in range(order + 1)]
    second = [weight[n] * (radial[n] / const(axial) - modes[n] * const(n**2 / axial**2))
              for n in range(order + 1)]
    sn, cs = w.wall.trig(const(axial))
    zero = Cx(Iv(0))
    pressure = -Cx(cs, sn) - sum((x*z for x, z in zip(value[2:], free)), zero)
    curvature = -sum((x*z for x, z in zip(second[2:], free)), zero)
    det = value[0]*second[1] - value[1]*second[0]
    assert det.abslo() > 0
    return [(pressure*second[1] - curvature*value[1])/det,
            (curvature*value[0] - pressure*second[0])/det, *free]


def work(row, reporting_radius=None, kappa=KAPPA, reject_below=-20):
    a = F(row["a"]) if reporting_radius is None else reporting_radius
    assert a*kappa < F(12, 5)
    assert TILT**2 <= (kappa**2 - 1)*(1-a*TILT)**2
    amplitudes = flat_column(row)
    assert len(amplitudes) < CUTOFF
    rows = w.trace.bessel_rows(a, CUTOFF + 2)
    regular = [source.bounds(j) for j, _ in rows]
    outgoing = [Cx(j, source.bounds(y)) for j, (_, y) in zip(regular, rows)]
    empty = [source.bounds(w.trace.j_interval(n, a*kappa)) for n in range(CUTOFF + 2)]
    f, g = [], []
    for n in range(CUTOFF + 2):
        regular_d = -regular[1] if n == 0 else (regular[n - 1] - regular[n + 1])*0.5
        outgoing_d = -outgoing[1] if n == 0 else (outgoing[n - 1] - outgoing[n + 1])*0.5
        z = amplitudes[n] if n < len(amplitudes) else Cx(Iv(0))
        pressure = Cx(regular[n]).timesi(n) + z*outgoing[n]
        conormal = Cx(regular_d).timesi(n) + z*outgoing_d
        f.append(3*pressure.re + 5*pressure.im)
        g.append(3*conormal.re + 5*conormal.im)

    total = Iv(0)
    half_tilt = const(TILT*a/2)
    for n in range(CUTOFF + 1):
        hf = f[n] + half_tilt*(f[abs(n-1)] + f[n+1])
        hg = g[n] + half_tilt*(g[abs(n-1)] + g[n+1])
        dn = const(n/a) - const(kappa)*empty[n+1]/empty[n]
        total += (1 if n == 0 else 2)*(hf*hg - dn*hf.sqr())

    # The text bounds D_n >= 0 and the incident pressure and conormal tails.
    x = a*kappa
    assert x**2/(2*(CUTOFF+2)*(1-x**2/(4*(CUTOFF+2)))) < 1
    leading = (a/2)**(CUTOFF-1)/factorial(CUTOFF-1)
    tail = 50*(1+a*TILT)**2*leading**2/(1-(a/(2*CUTOFF))**2)
    assert tail < F(1, 10**25)
    bound = total + const(tail)
    assert bound.hi < reject_below
    reported = ceil(F(float(bound.hi))*10**6)
    print(f"a={a}, clock (3,5), weighted rim work / circumference <= {reported / 10**6:.6f}")


def high_order_bound():
    a, order = F(296,125), 17
    modes = w.trace.bessel_rows(a, order)
    previous = w.trace.abs2_bounds(modes[order-1])[1]
    current = w.trace.abs2_bounds(modes[order])[0]
    assert a*a*previous < current/30 and 2*order-1 >= a*a
    b = a/20
    sqrt_upper = F(18,17)
    assert sqrt_upper**2 > 1+F(2,order)
    c = 1-F(2,order)-(2*b+b*b)*(1+F(2,order))*sqrt_upper
    assert c > F(7,12)
    print("At 2.368, the order-17 quadratic-tail coefficient exceeds 7/12.")


if __name__ == "__main__":
    w.wall.verify_constants()
    data = json.loads(Path(__file__).with_name("323-native-columns.json").read_text())
    assert [F(r["a"]) for r in data] == [F(921,400), F(2303,1000), F(461,200)]
    for row in data:
        source.check(row)
        work(row)
    high_order_bound()
