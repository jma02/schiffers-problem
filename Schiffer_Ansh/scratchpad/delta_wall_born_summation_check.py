"""Checks the fixed real-shell monopole and the explicit Born endpoint sum."""

from cmath import exp
from math import asin, cos, pi, sin, sqrt


def monopole(a, gap, x):
    return -exp(-2j*a) * sin(gap)**2 / (x + exp(1j*gap)*sin(gap))


def endpoint_sum(a, gap, count, duration):
    trace = exp(1j*gap)*sin(gap)
    coefficient = -exp(-2j*a)*sin(gap)**2
    weight = -1j*duration/2
    result = 0j
    for j in range(count):
        result += coefficient*weight
        coefficient *= -trace
        weight *= -1j*duration/(j+3)
    return result


if __name__ == '__main__':
    a = 0.5
    print('gap=pi/2, fixed out-of-Taylor-disk endpoint')
    for count in (8, 32, 128, 384):
        duration = sqrt(count)
        value = endpoint_sum(a, pi/2, count, duration)
        print(f'  N={count:3d}, T={duration:6.2f}, error={abs(value-monopole(a,pi/2,0)):.7g}')
    print('compact family approaching a shell monopole resonance')
    for epsilon in (0.1, 0.01, 0.001, 0.0001):
        gap = pi-epsilon
        x = -sin(gap)*cos(gap)
        value = monopole(a, gap, x)
        diff = abs(value-monopole(a, gap, 0))
        assert abs(diff-abs(cos(gap))) < 1e-10
        print(f'  epsilon={epsilon:g}, t={1/x:.7g}, finite-to-endpoint gap={diff:.9f}')
    print('strictly passive near-resonance, target limit 1/(1+loss)')
    for loss in (0.25, 1., 3.):
        x = 1/(10000-1j*loss)
        gap = pi-asin(2*x.real)/2
        diff = abs(monopole(a, gap, x)-monopole(a, gap, 0))
        assert abs(diff-1/(1+loss)) < 1e-7
        print(f'  loss={loss:g}, actual={diff:.9f}, limit={1/(1+loss):.9f}')
