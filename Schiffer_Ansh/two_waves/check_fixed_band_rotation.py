"""Enclose the boundary energy test in the fixed band. Requires python-flint."""
from pathlib import Path
from flint import arb
import runpy

data = runpy.run_path(str(Path(__file__).with_name("check_center_value.py")))
a, b = data["a"], data["b"]
p = b*b/a
s = arb("34.4709")
T = arb("34.6001")
tau = (1+1/(4*s*s)).sqrt()
assert b < s < p < arb("34.6") < T
assert 0 < tau*(T-s) < arb.pi()
d = 1/(2*s) + tau*(tau*(T-s)).cot()
for l in [1, 20]:
    h = data["H"](l, a).conjugate()
    value = (h*data["H"](l, s)).imag
    slope = (h*data["dH"](l, s)).imag
    assert abs(value) > arb(".001")
    test = d+slope/value
    print("order", l, "radial margin", test)
    assert test > (arb(7) if l == 1 else arb(".0059"))
