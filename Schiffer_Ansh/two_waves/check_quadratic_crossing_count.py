"""Checks for quadratic-crossing-count.md. Requires mpmath."""
import mpmath as mp

mp.mp.dps = 48
i = mp.j
c = mp.exp(i*mp.mpf("0.41"))
alpha = mp.mpf("0.63")
r = mp.mpf("14")
scale = mp.mpf("3")


def scattered(l):
    return mp.mpc(l+2, l*l-5)/(2+abs(l))**3


def mode(l, s):
    h = abs(l)
    b = mp.exp(-i*l*alpha)*mp.re(c*i**h)
    F = b*mp.besselj(h, s)
    F += c*scattered(l)*mp.hankel1(h, s)/2
    F += mp.conj(c*scattered(-l))*mp.hankel2(h, s)/2
    return F


for l in (-14, -3, 0, 5, 18):
    h = abs(l)
    b = mp.exp(-i*l*alpha)*mp.re(c*i**h)
    a = b + mp.conj(c*scattered(-l))
    d = (c*scattered(l)-mp.conj(c*scattered(-l)))/2
    f = mode(l, r)
    assert abs(f - a*mp.besselj(h, r)-d*mp.hankel1(h, r)) < mp.mpf("1e-40")
    assert abs(f - mp.conj(mode(-l, r))) < mp.mpf("1e-40")
    df = mp.diff(lambda s: mode(l, s), r)
    W = f*mp.diff(lambda s: mp.hankel2(h, s), r) - df*mp.hankel2(h, r)
    assert abs(W + 2*i*(b+c*scattered(l))/(mp.pi*r)) < mp.mpf("1e-40")
    width = h+2*10*scale
    second = mp.diff(lambda t: mode(l, r*mp.exp(t)), 0, 2)
    assert abs(second/width - (h*h-r*r)*f/width) < mp.mpf("1e-38")

for q in range(4, 1000):
    assert q <= 4*(q-3)
for p in range(2, 100):
    assert p <= 2*(p-1)
print("Phase split, Wronskians, logarithmic radial equation and degree bounds passed.")
