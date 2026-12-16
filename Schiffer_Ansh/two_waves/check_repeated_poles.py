"""Finite checks for repeated-poles-at-finite-coordinates.md (requires SymPy)."""
import cmath
import math
import sympy as sp

pi = math.pi


def at_angle(m, magnitude, theta):
    rot = cmath.exp(1j*theta)
    lo, hi = 0., 1.
    while hi**m * abs(hi*rot-1) < magnitude:
        hi *= 2
    for _ in range(66):
        mid = (hi+lo)/2
        if mid**m * abs(mid*rot-1) < magnitude:
            lo = mid
        else:
            hi = mid
    t = hi*rot
    return t, m*theta+cmath.phase(1-t)+pi


def root(m, magnitude, phi):
    q = (m-1)/2
    if m == 5 and magnitude <= 1:
        lo, hi = pi/3, 3*pi/4
    else:
        center = pi-pi/q if m % 4 == 1 and m >= 9 else pi
        lo, hi = center-pi/m, center+pi/m
    left = at_angle(m, magnitude, lo)[1]
    right = at_angle(m, magnitude, hi)[1]
    assert right-left > 2*pi
    target = phi + 2*pi*round(((left+right)/2-phi)/(2*pi))
    assert left < target < right
    for _ in range(54):
        theta = (lo+hi)/2
        t, value = at_angle(m, magnitude, theta)
        if value < target:
            lo = theta
        else:
            hi = theta
    assert abs(t**m*(t-1)/magnitude-cmath.exp(1j*phi)) < 1e-9
    return t, theta


def contours():
    count = 0
    for m in list(range(2, 23))+[33, 42, 83]:
        q = (m-1)/2
        for mag in [1e-8, .25, 1, 1.00001, 40, 1e7]:
            for angle in range(13):
                t, theta = root(m, mag, 2*pi*angle/13)
                assert t.real < .5
                start, end = theta-2*pi, theta
                if m % 2 == 0:
                    if math.cos(q*start) > 0:
                        start -= 2*pi
                    else:
                        end += 2*pi
                assert start < 0 < end
                if m != 5 or mag <= 1:
                    assert max(math.cos(q*start), math.cos(q*end)) < 1.e-9
                for turn in [start, end]:
                    for j in range(25):
                        r = abs(t)+(1-abs(t))*j/24
                        z = r*cmath.exp(1j*turn)
                        h = max(0., math.cos(q*turn))*r**(-q)
                        F = 2*q*cmath.sqrt((1-t)*(z-t))
                        assert abs(F.real)+h < 1+2*q*(1-t.real)
                for j in range(72):
                    z = cmath.exp(2j*pi*j/72)
                    F = 2*q*cmath.sqrt((1-t)*(z-t))
                    bound = q*abs(1+z.conjugate()-2*t.real)
                    assert abs(F.real) <= bound+1e-8
                    assert bound <= 2*q*(1-t.real)+1e-8
                if m % 2 == 0:
                    assert math.cos(2*pi*q) < -.999999
                count += 1
    print(count, "parameter choices, angular and radial inequalities passed")


def identities():
    p, s, u = sp.symbols("p s u")
    # s = zeta-a.  u = 1/T.  b=1+p*s, so f0=1/b.
    b = 1+p*s
    f0 = 1/b
    f, B, term = f0, sp.Integer(1), f0
    for j in range(1, 5):
        h = sp.cancel(sp.diff(term, p)/s)
        h0 = h.subs(s, 0)
        term = sp.cancel((h0-h)/b)
        assert term.subs(s, 0) == 0
        f += term*u**j
        B += h0*u**j
        residual = sp.diff(f, p)/s+(f*b-B)/u
        assert sp.cancel(residual-u**j*sp.diff(term, p)/s) == 0
    m, r, t, y = sp.symbols("m r t y", positive=True)
    exponent = (m-1-2*t)/(m+1)
    assert sp.simplify(1-exponent-2*(1+t)/(m+1)) == 0
    F = 2*t*sp.sqrt((1+r)*(y+r))
    assert sp.simplify(sp.diff(F, y).subs(y, 1)-t) == 0
    print("parameter derivative, kernel normalization and scale identities passed")


if __name__ == "__main__":
    contours()
    identities()
