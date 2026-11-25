"""Arb root enclosures for the critical access of the fixed outer oval."""

import sys
if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])
from flint import acb, arb, ctx

ctx.prec = 128
radius = arb("0.00000003")
centers = [(".67425549", ".07812340"), ("-.13517693", "-.55883019"),
           ("-.53182386", ".17121089"), ("-.00725471", ".30949591")]
a, b, c = [arb(s)*acb(0, arb(t)).exp()
           for s, t in [(".32",".22"), (".16",".85"), (".045","-.41")]]
disk_center = acb(arb(".10"), arb("-.57"))

for i, (x, y) in enumerate(centers):
    z = acb(arb(x), arb(y))
    p = 2*z**4-a*z*z-2*b*z-3*c
    derivative = 8*z**3-2*a*z-2*b
    error = abs(p)+radius**2*abs(12*z*z-a)+radius**3*abs(8*z)+2*radius**4
    assert error < radius*abs(derivative)
    # Rouché gives one root in the circle. The enclosing rectangle suffices
    # for every following target calculation.
    root = acb(arb(arb(x), radius), arb(arb(y), radius))
    terms = [a/root, b/root**2, c/root**3]
    value = 2*root+sum(terms)
    gap = abs(value-disk_center)
    print("Critical value and distance from core center", value, gap)
    if i == 0:
        assert value.real > arb("2.20485") and gap > arb("2.28076")
        assert all(t.real > 0 for t in terms)
        eta = (value-disk_center)/gap
        assert all((eta.conjugate()*t).real > 0 for t in terms)
    else:
        assert gap < arb("2.09")
