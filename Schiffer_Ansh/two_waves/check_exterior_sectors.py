"""Deterministic checks for the sector argument, with logarithmic size comparisons."""
from decimal import Decimal, getcontext
from cmath import exp
getcontext().prec = 70
from math import pi, log

for derivative in [1.5, 2., 3+1j, 1.51-6j, 100+7j]:
    q = 1/derivative
    direction = 1 if q.imag >= 0 else -1
    assert q.real+1e-15 >= 1.5*abs(q)**2
    for i in range(1, 401):
        theta = direction*2*pi*i/400
        assert exp(1j*q*theta).real < 1

for j in range(-16, 17):
    q0 = exp(1j*j*pi/32)
    phase = max([pi/4, -pi/4], key=lambda a: abs((1j*q0*exp(1j*a)).real))
    direction = -1 if (1j*q0*exp(1j*phase)).real > 0 else 1
    q = q0*1e-6
    for i in range(51):
        f = exp(1j*(phase+q*direction*2*pi*i/50))
        assert f.real > .65 and (1j*direction*q*f).real < -.6*abs(q)

for H in [100., 200., 500.]:
    for power in [.25, 1, 1.5, 2, 4, 7]:
        a = H**power
        L = a+H/4+8
        d = H**-3
        # In double precision both distances can round to the same number.
        A, h = Decimal(a), Decimal(H)
        radius = A+h/4+8
        D = ((A+2)**2+Decimal(str(pi))**2).sqrt()
        assert (radius/D).ln() >= h/(4*radius)
        # Relative to r, compare the Green lower bound to exp(H/4).
        log_gain = H/2+log(H)-log(log(2*L/d))+log(H/(4*L))
        # The comparison is asymptotic. At H=100 the seventh power still loses.
        assert (log_gain > H/4) == ((H, power) != (100., 7))
print("Complex turns, 33 shrinking directions and polynomial-size Green disk tests passed.")
