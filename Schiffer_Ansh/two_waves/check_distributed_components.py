"""Verify the example in Section 7 of distributed-components-between-two-walls.md.

Requires python-flint. Reuse the interval proof of the crossing before
checking the two logarithmic derivatives. All comparisons use real balls.
"""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def check():
    certified = run_path(str(Path(__file__).with_name("check_center_value.py")))
    ctx.prec = 256
    a, b = certified["a"], certified["b"]

    def logarithmic_derivative(m):
        j = b.bessel_j(m)
        assert abs(j) > arb("0.03")
        d = (b.bessel_j(m-1) - b.bessel_j(m+1))/2
        return d/j

    diff = logarithmic_derivative(21)-logarithmic_derivative(19)
    assert arb("-3.565") < diff < arb("-3.564")
    print("Difference of radial logarithmic derivatives", diff)

    # Check the sign of the Wronskian on a grid of interior radii.
    # The proof on the full interval is in Section 3.
    def radial(m, r):
        ja, ya = a.bessel_j(m), a.bessel_y(m)
        z = ja*r.bessel_y(m) - ya*r.bessel_j(m)
        dz = m*z/r - ja*r.bessel_y(m+1) + ya*r.bessel_j(m+1)
        return z, dz

    for j in range(1, 50):
        r = a + (b-a)*j/50
        z1, d1 = radial(1, r)
        z20, d20 = radial(20, r)
        assert z20 > 0 and r*(d1*z20-z1*d20) < 0
    print("Checked 49 radial values.")


if __name__ == "__main__":
    check()
