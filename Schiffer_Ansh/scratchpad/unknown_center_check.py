"""Deterministic numerical checks of the planar logarithmic center moments."""

import cmath
import math


K = 1.7
SITES = ((-0.9, -0.4), (0.95, -0.6), (0.12, 0.8), (0.0, -0.2))


def quadric(radius, angle):
    z = cmath.rect(radius, angle)
    return z, (z + 1 / z) / 2, (z - 1 / z) / (2j)


def log_centered(z, index):
    factor = 0.4 + 0.14 * index
    return cmath.log((1 + cmath.exp(2 / z)) *
                     (3 + cmath.cosh(cmath.sqrt(factor * z))))


def source_logs(radius, angle, sites):
    z, x, y = quadric(radius, angle)
    return [log_centered(z, index) - 1j * K * (cx * x + cy * y)
            for index, (cx, cy) in enumerate(sites)]


def log_modulus(log_terms):
    maximum = max(term.real for term in log_terms)
    scaled = sum(cmath.exp(term - maximum) for term in log_terms)
    return maximum + math.log(abs(scaled))


def center_from_moments(radius, site, steps=2048):
    sine = 0.0
    cosine = 0.0
    for index in range(steps):
        angle = 2 * math.pi * (index + 0.37) / steps
        value = source_logs(radius, angle, (site,))[0].real
        sine += value * math.sin(angle)
        cosine += value * math.cos(angle)
    scale = 4 / (K * steps * radius)
    return sine * scale, -cosine * scale


def hull_error(radius):
    t = (radius - 1 / radius) / 2
    error = 0.0
    for index in range(51):
        angle = 2 * math.pi * (index + 0.29) / 51
        px, py = math.sin(angle), -math.cos(angle)
        exact = max(cx * px + cy * py for cx, cy in SITES)
        observed = log_modulus(source_logs(radius, angle, SITES)) / (K * t)
        error = max(error, abs(observed - exact))
    return error


if __name__ == "__main__":
    site = (0.55, -0.8)
    print("radius    center_x     center_y      hull_error")
    for radius in (16, 64, 256, 1024, 4096, 16384):
        x, y = center_from_moments(radius, site)
        h_error = hull_error(radius)
        print(f"{radius:6d}  {x:10.6f}   {y:10.6f}    {h_error:.6f}")
    assert math.hypot(x - site[0], y - site[1]) < 0.005
    assert h_error < 0.012
