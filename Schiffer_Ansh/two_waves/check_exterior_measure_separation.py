"""Checks for the oscillatory contour and interval potential in the proof."""
from math import cos, sin, log, sqrt, pi, exp
from cmath import exp as cexp


def contour(t, M, delta):
    if t <= delta:
        return exp(t/delta*log(M))
    if t <= pi-delta:
        return M
    if t <= pi+delta:
        return exp((pi-t)/delta*log(M))
    return 1/M


for j in range(1024):
    t = -pi/6+2*pi*j/1024
    rho = contour(t, 5, pi/6)
    w = rho*cexp(1j*t)
    first = (.5j*(w+1/w)).real
    end = (.5j/w).real
    assert abs(first+.5*(rho-1/rho)*sin(t)) < 1e-13
    assert first <= 1e-13
    if sin(t) < -.51:
        assert end < 0
    assert abs((first-end)+.5*rho*sin(t)) < 1e-13

# Every monomial of the endpoint sum integrates to zero on the enlarged circle.
n = 4096
circle = [cexp(2j*pi*j/n) for j in range(n)]
for m in range(1, 12):
    val = sum(cexp(1j*3/w)/w**m for w in circle)/n
    assert abs(val) < 1e-12

# F(p)=p, X=K/2, Y=K/2, lambda=1. The horizontal contribution
# is J_1(K), also the angular mode of exp(i K cos(theta)).
for K in [1, 3, 7, 25, 100, 400, 900]:
    mode = sum(cexp(1j*K*w.real)/(1j*w) for w in circle)/n
    assert abs(mode.imag) < 1e-12
    assert sqrt(K)*abs(mode) < 1
    if K <= 7:
        term = K/2
        val = term
        for l in range(1, 70):
            term *= -K*K/(4*l*(l+1))
            val += term
        assert abs(val-mode) < 1e-12

# Off the slit, integrate the scaled Green function using midpoints.
from math import log1p
for w in [1+.7j, 2., .01+4j, .2-.3j]:
    for R in [100., 1e4, 1e8]:
        s = sum(.5*log1p(4*t*w.real/abs(w-t)**2)
                for t in (R*(1+(j+.5)/n) for j in range(n)))*R/n
        assert abs(s/w.real-2*log(2)) < 20/R**2+1e-7
print("Contour signs, 11 endpoint cancellations, 7 oscillatory modes and 12 slit tests passed.")
