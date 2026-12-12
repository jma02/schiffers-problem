"""Check the numerical inequalities in Section 2 using rational bounds."""
from fractions import Fraction as F
from math import factorial

pi_upper = F(22, 7)
pi_lower = F(314, 100)
e_upper = F(2719, 1000)

# J_0(sqrt(6)) < 0 by the alternating series, decreasing after j = 1.
assert sum((-F(3, 2)) ** j / factorial(j) ** 2 for j in range(9)) < 0
assert e_upper * 6 / (4 * pi_lower) < F("1.3")

eps, t = F("1e-17"), F("1e-8")
r, s, eta = F(".9996"), F("1.0004"), F(".0016")
assert (2*t + t*t - eps)*t*t > 6*eps*(1+eps)*(t+eps)
assert (1-t)**2 >= (1-4*t)*(1+t)**2
assert 2*(1-4*t) > (1+t)**2
h = 6*t + t*t
error = F(".00035")
assert error**2 > 2*h
assert (r+error)**2 < 1-4*t-h and 1+t+error < s
assert 4+eps - 4*(1-4*t) < 17*t

loss = F("1.3") * pi_upper * (4*(s*s-r*r) + 17*t)
assert loss < F(".027")
angle = F(".05")
assert (s*s-(r-eta)**2)/(4*r*r) < angle**2/2 - angle**4/24
assert r+eta > s > 1
exceptional = 12*2*angle + 4*17*pi_upper*t/(r+eta-s)
assert exceptional < F("1.203")
trace = F("1.3") * F("1.203") + 4*eta*18/r
assert trace < F("1.68")
energy = 8*(3-F(".027"))/r**2 - 3*F("1.68")
assert energy > F("18.7")
print("All rational checks passed. Lower bound for the energy:", float(energy))
