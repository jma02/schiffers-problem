"""On-shell operator control, not an obstacle solver. NumPy only."""

import numpy as np


def matrices(size, t):
    theta = 2 * np.pi * np.arange(size) / size
    angles = theta[[0, size // 6, size // 4]]
    g = np.prod(np.sin(theta[:, None] - angles)**2, axis=1) + t
    h = np.cos(theta - .37)
    h /= np.linalg.norm(h)
    gh = g * h
    identity = np.eye(size)
    proj = identity - np.outer(gh, gh) / (gh @ gh)
    r = .75
    heat = (1 - r**2) / (1 - 2*r*np.cos(theta[:, None] - theta) + r**2) / size
    b = .5 * g[:, None] * (proj @ heat @ proj) * g[None, :]
    w, v = np.linalg.eigh(b)
    shared = identity + np.expm1(.7j) * np.outer(h, h)
    s1, s2 = [shared @ ((v * np.exp(1j * n * w)) @ v.T) for n in (1, 2)]
    return s1, s2


def check(size):
    es = np.eye(size)
    cols = [0, size // 6, size // 4]
    a, b = matrices(size, 0)
    delta = size * (b - a)
    for s in (a, b):
        assert np.max(abs(s.conj().T @ s - es)) < 2e-13
        assert np.max(abs(s - np.roll(s.T, (size // 2, size // 2), axis=(0, 1)))) < 2e-13
    same = np.max(abs(delta[:, cols]))
    common = np.min(np.max(size * abs((a - es)[:, cols]), axis=0))
    assert same < 2e-12 and common > .2 and np.max(abs(delta)) > .05

    slopes = []
    for step in (.002, .0002):
        p, q = matrices(size, step)
        m, n = matrices(size, -step)
        derivative = size * ((q - p) - (n - m)) / (2 * step)
        slopes.append(np.max(abs(derivative[:, cols]), axis=0))
    np.testing.assert_allclose(*slopes, rtol=.002)
    print(f"grid={size}: matched gap={same:.2e}, smallest common column sup={common:.6f}, "
          f"other-column max gap={np.max(abs(delta)):.6f}")
    print(f"  sup of radial slope on matched columns: {slopes[-1].round(7)}")
    return slopes[-1]


if __name__ == "__main__":
    coarse, fine = check(72), check(144)
    np.testing.assert_allclose(coarse, fine, rtol=.04)
