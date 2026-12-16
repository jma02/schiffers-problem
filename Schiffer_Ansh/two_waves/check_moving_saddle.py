"""Checks of the moving saddle and logarithmic potential comparisons."""
from math import asinh, cosh, exp, log, pi, sin, sinh, sqrt
import cmath

# Entire amplitude exp(D w)*(1-w/d) at prescribed saddle argument y=0.
# The move from x1 to the origin passes through the zero at w=d.
for K in [1e12, 1e15, 1e18]:
    D = K**.8
    d = 12/sqrt(D)
    P = D-1/d
    shift = asinh(P/K)
    assert shift > d
    assert abs(K*sinh(shift)/P-1) < 1e-14
    assert d**(-2) < D/100
    # Exact ratio on the displaced contour in a stable form.
    def ratio(t):
        phase = (-2*K*cosh(shift)*sin(t/2)**2
                 + 1j*(P*(t-sin(t))+t/d))
        return cmath.exp(phase)*(1-1j*t/d)

    n = 4096
    val = sum(ratio((-12+24*(j+.5)/n)/sqrt(K)) for j in range(n))
    val *= 24/n/sqrt(2*pi)
    assert abs(val-1) < 2e-4
    for j in range(-20, 21):
        t = j/(2*sqrt(K))
        assert abs(ratio(t)) <= exp(-K*t*t/3)+1e-15

# Potential of uniform area on a unit disk divided by pi.
def potential(w):
    r = abs(w)
    return log(r) if r >= 1 else (r*r-1)/2


# F_h(y) = y+q*h, h=w+2. The second potential is harmonic
# in a neighborhood where the shifted target avoids the unit disk.
for q in [.02, .01, .005]:
    w = -1+q/3
    def diff(z):
        return potential(z)-potential(z-q*(z+2))
    s = q/25
    assert abs(w) < 1 and abs(w-q*(w+2)) > 1
    lap = (sum(diff(w+s*u) for u in [1, -1, 1j, -1j])-4*diff(w))/s**2
    assert abs(lap-2) < 5e-6
    assert abs(diff(w)) < 2*q
print("3 crossings through an amplitude zero and 3 moving-potential Laplacians passed.")
