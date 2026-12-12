"""Check both lifted self-intersections in Section 4 using mpmath.

These checks illustrate the exact formulas. They do not certify
existence of the scattering configuration assumed for contradiction.
"""

import mpmath as mp

mp.mp.dps = 60


def check(p, u, v, winding, turns):
    def value(s):
        return winding*s + u*mp.exp(p*s) - v*mp.exp(-p*s)

    def tangent(s):
        return mp.diff(value, s), -mp.diff(value, -s)

    if winding:
        assert p*(u + v) < 1
        # Bisection excludes the trivial root at the origin.
        lo, hi = mp.mpf(0), mp.mpf(1)
        while hi > (u+v)*mp.sinh(p*hi):
            hi *= 2
        for _ in range(205):
            mid = (hi+lo)/2
            if mid > (u+v)*mp.sinh(p*mid):
                lo = mid
            else:
                hi = mid
        x = (hi+lo)/2
        s, t = x+1j*mp.pi/p, -x+1j*mp.pi/p
    else:
        x = mp.acosh(mp.pi*turns/(u+v))/p
        s = x+1j*mp.pi/(2*p)
        t = -s

    shift = 2j*mp.pi*turns
    a, b = tangent(s)
    c, d = tangent(t)
    err = max(abs(value(s)-value(t)-shift),
              abs(value(-s)-value(-t)+shift), abs(c+b), abs(d+a))
    gap = abs(abs(a)-abs(b))
    print(p, winding, turns, mp.nstr(x, 9), mp.nstr(err, 5), mp.nstr(gap, 9))
    assert x > 0 and err < mp.mpf("1e-50") and gap > mp.mpf("1e-5")


if __name__ == "__main__":
    print("p winding turns root error tangent_modulus_gap")
    for degree in (1, 2, 5, 17):
        check(degree, mp.mpf("0.31")/degree, mp.mpf("0.12")/degree, 1, 0)
        check(degree, mp.mpf("0.17")/degree, mp.mpf("0.81")/degree, 1, 0)
    for l in (1, 5, 23):
        check(1, mp.mpf("0.4"), mp.mpf("0.1"), 0, l)
