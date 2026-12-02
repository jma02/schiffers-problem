"""Explicit whole-plane H1 and relative capacity lower bounds from one wave."""
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
trace = import_module("162-trace")


def verify():
    trace.verify_constants()
    for a, b, norm, relative, ambient in [
        ("2.22", "2.34", ".73", ".1407", ".00199"),
        ("2.23", "2.35", ".67", ".1002", ".00142"),
        ("2.23", "2.35", ".73", ".1190", ".00169"),
        ("2.33", "2.38", ".67", ".0453", ".000113"),
    ]:
        a, b, norm, relative, ambient = map(F, (a, b, norm, relative, ambient))
        (j, y) = trace.bessel_rows(b, 1)[0]
        assert j[0] > 0 and y[0] > 0
        s = y[1]/j[0]
        low = 8*norm**2/(s+trace.usqrt(1+s*s))
        assert low > relative and low / (1 + 1/(b-a)**2) > ambient
        print(f"a={a}, b={b}, S>={norm}: relative cap > {relative}; H1 cap > {ambient}.")


if __name__ == "__main__":
    verify()
