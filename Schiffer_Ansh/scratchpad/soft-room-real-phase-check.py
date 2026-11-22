"""Deterministic 3D check of the real-phase far-field reconstruction identities."""
from cmath import exp
from math import cos, pi, sin, sqrt


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def directions():
    # Eight-point Gauss-Legendre in latitude cosine, trapezoid in longitude.
    positive = [
        (0.1834346424956498, 0.3626837833783620),
        (0.5255324099163290, 0.3137066458778873),
        (0.7966664774136267, 0.2223810344533745),
        (0.9602898564975363, 0.1012285362903763),
    ]
    for root, weight in positive:
        for z in (root, -root):
            r = sqrt(1 - z*z)
            for j in range(32):
                t = 2*pi*j/32
                yield (r*cos(t), r*sin(t), z), weight*2*pi/32


def fourier(k, atoms, omega):
    return sum(c * exp(-1j*k*dot(omega, y)) for y, c in atoms)


def projection(k, atoms, omega, alpha):
    f = fourier(k, atoms, omega)
    paired = fourier(k, atoms, tuple(-w for w in omega)).conjugate()
    return (exp(-1j*alpha)*f + exp(1j*alpha)*paired)/2


def kernel(k, x, y):
    r = sqrt(sum((a-b)**2 for a, b in zip(x, y)))
    return exp(1j*k*r)/(4*pi*r)


def check_reconstruction():
    k = 1.3
    alpha = 0.37
    x = (0.43, -0.29, 0.81)
    d = (0.6, 0, 0.8)
    atoms = [((0.11, -0.18, 0.24), 0.8 + 0.6j),
             ((-0.25, 0.12, -0.25), -0.3 + 1.1j)]
    inc = exp(1j*k*dot(x, d))
    exact = (exp(-1j*alpha)*(inc - sum(c*kernel(k, x, y) for y, c in atoms))).real
    scalar = cos(k*dot(x, d)-alpha)
    scalar -= sum((exp(-1j*alpha)*c).real * kernel(k, x, y).real for y, c in atoms)
    integral = sum(w*exp(1j*k*dot(omega, x))*projection(k, atoms, omega, alpha+pi/2)
                   for omega, w in directions())
    result = scalar + k*integral/(16*pi*pi)
    assert abs(result-exact) < 2e-13, (result, exact)
    return abs(result-exact)


def blind_defect(k, atoms):
    mass = 0.0
    correlation = 0j
    for direction, weight in directions():
        f = fourier(k, atoms, direction)
        mass += weight*abs(f)**2
        correlation += weight*f*fourier(k, atoms, tuple(-x for x in direction))
    return (mass-abs(correlation))/2


def check_rank():
    phase = exp(0.71j)
    a, b = (0, 0, 0), (0.41, -0.35, 0.22)
    one = blind_defect(1, [(a, phase), (b, -1.7*phase)])
    two = blind_defect(1, [(a, 1), (b, 1j)])
    assert abs(one) < 2e-12 and two > 0.1, (one, two)
    return one, two


if __name__ == '__main__':
    print('Explicit real-phase reconstruction error:', check_reconstruction())
    print('Angular defects for rank-one and rank-two test sources:', check_rank())
