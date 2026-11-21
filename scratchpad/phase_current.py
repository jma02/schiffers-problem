"""Winding and weighted phase moments for exact Helmholtz fields. Standard library."""

from cmath import exp, phase
from math import cos, hypot, pi, sin


def winding(samples):
    return sum(phase(b * a.conjugate()) for a, b in zip(samples, samples[1:] + samples[:1])) / (2*pi)


def square_moments(count, half=False):
    width = pi / 2 if half else pi
    total, weights, first, second = 0j, 0., 0j, 0j
    grid = [((i + .5) / count) for i in range(count)]
    yy = [(2*cos(pi*t), 2*sin(pi*t)) for t in grid]
    for t in grid:
        f, dx = cos(width*t), sin(width*t)
        for g, dy in yy:
            amp = hypot(f, g)
            p = complex(f, g) / amp
            weight = ((g*dx)**2 + (f*dy)**2) / amp**2
            total += p**2
            weights += weight
            first += weight*p
            second += weight*p**2
    return (total / count**2, first / weights, second / weights)


if __name__ == "__main__":
    for count in (128, 256, 512):
        raw, first, second = square_moments(count)
        _, cut_first, _ = square_moments(count, half=True)
        print(f"grid {count}: raw M2={raw.real:.7f}, weighted M2={second.real:.7f}, "
              f"cut-domain weighted M1={cut_first.real:.7f}")
        assert abs(raw) > .2 and abs(first) < 1e-12 and cut_first.real > .4
        assert abs(second) < 12 / count**2
    angles = [2*pi*i/256 for i in range(256)]
    for eps in (.3, .05):
        square = [complex(cos(pi/2 + eps*cos(t)), 2*cos(pi/2 + eps*sin(t))) for t in angles]
        monopole = []
        for t in angles:
            x, z = 2 + eps*cos(t), eps*sin(t)
            r = hypot(x, z)
            monopole.append(exp(1j*z) - 2*exp(1j*(r-2))/r)
        print(f"loop radius {eps:g}: square winding {winding(square):.6f}, "
              f"plane-plus-monopole winding {winding(monopole):.6f}")
        assert abs(winding(square)-1) < 1e-12 and abs(winding(monopole)-1) < 1e-12
