"""Tests of the incident-pole selection and the finite-segment calculation."""
from cmath import exp, cos, sin, sqrt
from math import pi

def pole(a, s):
    return 1-(a/s+s/a)/2

def check_selection(s, angles):
    eligible = []
    for t in angles:
        for a in [exp(1j*t), -exp(1j*t)]:
            if abs(a-s) < 1e-10:
                continue
            if abs(s) < 1-1e-10 and (a/s).real > 1e-10:
                continue
            eligible.append(pole(a, s))
    for p in eligible:
        if abs(p)<1e-10 or abs(p-2)<1e-10:
            continue
        def avoids(q):
            return abs((q/p).imag)>1e-9 or (q/p).real<0 or (q/p).real>1+1e-9
        if avoids(2) and any(avoids(q) for q in eligible):
            return
    raise AssertionError((s, angles, eligible))

for r in [.1, .8, 1, 1.1, 70]:
    for j in range(24):
        for k in range(1, 12):
            check_selection(r*exp(2j*pi*j/24), [0, k*pi/12])

# Pole (2) in the first summand of (4), at theta=t. Then
# Res_v B(v,0)/sqrt(v) = sin(t)/(2i cos(t/2) sqrt(1-cos(t))).
for t in [.35, 1.2+.2j, 1.4-1j]:
    a = exp(1j*t)
    p = pole(a, 1)
    theta = t+1.e-6
    v = 1-cos(theta)
    value = (a/(exp(1j*theta)-a)+a/(exp(-1j*theta)-a))/(2*sqrt(1-v/2)*sqrt(v))
    assert abs((v-p)*value+1j/sqrt(2)) < 1e-5

# Two straight rays and a closing arc enclosing the simple pole at 1.
# For v^{-1/2} dv substitute v=u^2 at the vertex.
def simpson(f, a, b, n=6000):
    step = (b-a)/n
    return step/3*(f(a)+f(b)+sum((4 if j%2 else 2)*f(a+j*step) for j in range(1,n)))

L, delta = 1.7, .23
for T in [1, 3, 7]:
    def ray(phi):
        q = sqrt(L)*exp(.5j*phi)
        return simpson(lambda t: 2*q*exp(-T*(t*q)**2)/((t*q)**2-1), 0, 1)
    def arc(phi):
        v = L*exp(1j*phi)
        return 1j*sqrt(v)*exp(-T*v)/(v-1)
    result = ray(-delta)-ray(delta)+simpson(arc,-delta,delta)
    assert abs(result/(2j*pi*exp(-T))-1)<1e-9
print("1320 pole selections, 3 angular residues and 3 closed Laplace contours passed.")
