"""Numerical Galerkin check of the first four actual planar shell levels."""

import argparse

import numpy as np


def shifted_levels(epsilon, angles, heights):
    # Odd angular count keeps the periodic trigonometric derivative nonsingular
    # on nonconstant modes. The width is specified in the reference polar angle.
    theta = 2*np.pi*np.arange(angles)/angles
    r = 1 + .12*np.cos(2*theta) + .04*np.sin(3*theta) + .03*np.sin(4*theta)
    rp = -.24*np.sin(2*theta) + .12*np.cos(3*theta) + .12*np.cos(4*theta)
    rpp = -.48*np.cos(2*theta) - .36*np.sin(3*theta) - .48*np.sin(4*theta)
    speed = np.hypot(r, rp)
    curvature = (r*r + 2*rp*rp - r*rpp) / speed**3
    potential = 1 + (1-np.cos(theta))*(1+.15*np.sin(theta))
    potential_prime = np.sin(theta)*(1+.15*np.sin(theta)) + .15*(1-np.cos(theta))*np.cos(theta)
    height = np.pi/np.sqrt(potential)
    height_prime = -.5*height*potential_prime/potential

    frequencies = np.fft.fftfreq(angles)*angles
    derivative = np.fft.ifft(1j*frequencies[:, None]*np.fft.fft(np.eye(angles), axis=0), axis=0).real
    transverse_indices = np.arange(1, heights+1)
    quadrature, weights = np.polynomial.legendre.leggauss(max(16, 3*heights))
    mass = np.zeros((angles*heights, angles*heights))
    stiffness = np.zeros_like(mass)
    for y, weight in zip((1+quadrature)/2, weights/2):
        vals = np.sqrt(2)*np.sin(np.pi*transverse_indices*y)
        derivs = np.sqrt(2)*np.pi*transverse_indices*np.cos(np.pi*transverse_indices*y)
        w = np.kron(np.eye(angles), vals)
        wr = np.kron(np.eye(angles), derivs)
        ws = np.kron(derivative, vals) - (y*height_prime/height)[:, None]*wr
        tangent_speed = speed*(1+epsilon*height*curvature*y)
        density = epsilon*height*tangent_speed
        assert min(tangent_speed) > 0
        mass += weight*w.T @ (density[:, None]*w)
        stiffness += weight*ws.T @ ((epsilon*height/tangent_speed)[:, None]*ws)
        stiffness += weight*wr.T @ ((tangent_speed/(epsilon*height))[:, None]*wr)

    # Solve the shifted generalized eigenproblem, using the exact leading
    # threshold V0/epsilon^2, to keep the final comparison on oscillator scale.
    lower = np.linalg.cholesky(mass)
    first = np.linalg.solve(lower, epsilon*stiffness-mass/epsilon)
    regular = np.linalg.solve(lower, first.T).T
    return np.linalg.eigvalsh((regular+regular.T)/2)[:4]


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--angles", type=int, default=161)
    args.add_argument("--heights", type=int, default=6)
    options = args.parse_args()
    assert options.angles % 2 == 1
    speed_at_p = np.hypot(1.12, .24)
    oscillator = (2*np.arange(4)+1)/(np.sqrt(2)*speed_at_p)
    print("Oscillator", oscillator)
    for scale in (.04, .02, .01, .005):
        print(f"epsilon={scale:g}", shifted_levels(scale, options.angles, options.heights), flush=True)
