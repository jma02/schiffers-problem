"""Exact rational endpoint checks for the lower, star and stretched-log bounds."""
from fractions import Fraction as F
from math import factorial


def exp_lower(x, order=18):
    return sum(x**j / factorial(j) for j in range(order + 1))


def exp_upper(x, order=18):
    return exp_lower(x, order) + x**(order+1) / factorial(order+1) / (1-x/(order+2))


t = F(1, 20)
v = t*t
uncorrected = 1 - 3*t
wall = (F(1,3)+t) / uncorrected * (4 + 4/uncorrected) + 4 / uncorrected
real_lower_error = F(3,2) * (F(9,2) + wall)
real_upper_error = F(3,2) * (F(25,6) + wall)
imag_error = 3 + 3*(1 + (F(1,3)+t)/uncorrected)
assert max(real_lower_error,real_upper_error) < 20
assert imag_error < F("7.36")
assert 40 + F("7.36")**2 < 95
assert 40 + 400*v + F("7.36")**2 < 96
star = F(8,3)
star_error = (40 + F("7.36")**2 + 400*v + 2*star)/(1-star*v)**2
assert star_error < 104

# 1/log(2) to the 1/3 power is below 1.14.
assert exp_upper(F(".69")) < 2 and F(".69")*F("1.14")**3 > 1
assert (9*F("1.14") + F(3,2))/(1-F(3,2)*v) < 12
assert exp_lower(F("1.8")) > 6 and exp_lower(F("1.505")) > F(9,2)
assert F("1.8") + 26*F("1.505") < 41
assert F(1,4)/(1-v/6) < F(".26")
assert F(3,2)/(1-F(3,2)*v) < F("1.51")
assert (F(152-97-12,12))**3 > 43
print("Passed exact lower, star, single-lift, annular and final constants.")
