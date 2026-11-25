"""Mixed Dirichlet shape variations and the logarithmic term in the planar DtN."""

import numpy as np
from scipy.special import hankel1


K = 2.1
A = 1.
D_ANGLE = -.4


def disk_symbol(n):
    z = K*A
    return K*hankel1(n-1, z)/hankel1(n, z) - n/A


def bump(theta, center, width=.95):
    x = np.angle(np.exp(1j*(theta-center)))/width
    inside = abs(x) < 1
    values = np.zeros_like(x)
    values[inside] = np.exp(-x[inside]**2 / (1-x[inside]**2))
    return values


def cross_derivative(order, steps):
    theta = 2*np.pi*np.arange(4*order+4)/(4*order+4)
    n = np.arange(-order, order+1)
    angular = np.exp(1j*np.outer(theta, n))
    analysis = angular.conj().T / len(theta)
    lam = disk_symbol(abs(n))
    h, l = bump(theta, -.7), bump(theta, 1.6)
    assert not np.any(h*l)
    direction = np.cos(theta-D_ANGLE)
    incident = np.exp(1j*K*A*direction)
    # Disk calculation: b is the true total normal trace; Lambda is
    # applied to two smooth boundary inputs, not to a truncated singular kernel.
    b = 1j*K*direction*incident - angular @ (lam*(analysis @ incident))
    trace = h*(angular @ (lam*(analysis @ (l*b)))) + l*(angular @ (lam*(analysis @ (h*b))))
    r_probe, phi_probe = 1.21, .48
    ha = hankel1(abs(n), K*A)
    at_probe = np.exp(1j*n*phi_probe)*hankel1(abs(n), K*r_probe)/ha
    predicted = at_probe @ (analysis @ trace)

    def direct(t, s):
        r = A + t*h + s*l
        matrix = angular*hankel1(abs(n), K*r[:, None])/ha
        rhs = -np.exp(1j*K*r*direction)
        coef = np.linalg.lstsq(matrix, rhs, rcond=None)[0]
        # Incident term at the probe cancels from the mixed difference.
        return at_probe @ coef

    gaps = []
    for step in steps:
        mixed = sum(i*j*direct(i*step, j*step) for i in (-1, 1) for j in (-1, 1))/(4*step**2)
        gaps.append(abs(mixed-predicted))
        print(f"  order {order:2}, step {step:.3g}: direct={mixed:.8f}, error={gaps[-1]:.3e}")
    return predicted, gaps


def log_control():
    n = np.arange(1, 129)
    correction = K*hankel1(n-1, K*A)/hankel1(n, K*A)
    limit = K*K*A/2
    print(f"n*(lambda_n+n/a): {np.round((n*correction).real[[15, 31, 63, 127]], 6)}, "
          f"predicted {limit:.6f}")
    assert abs((n*correction)[-1]/limit-1) < .01
    residual = correction.real - limit/n
    # With dtheta/(2*pi), subtract the exact Laplace csc^2 kernel before
    # testing the smooth weight -sin(s)^2. The summed residual is bounded.
    def quotient(s):
        regular = disk_symbol(0).real + 2*np.dot(residual, np.cos(n*s))
        logarithm = -2*limit*np.log(2*np.sin(s/2))
        return -(np.sin(s)/s)**2 * (regular+logarithm)

    scales = (.08, .02, .005, .00125, .0003125)
    slopes = [(quotient(s)-quotient(s/2))/np.log(2) for s in scales]
    print(f"regularised divided differences: {np.round(slopes, 6)}, predicted {2*limit:.6f}")
    assert abs(slopes[-1]/(2*limit)-1) < .001


if __name__ == "__main__":
    print("Soft disk, disjoint smooth bumps: direct deformed-wall solves versus mixed trace")
    coarse, _ = cross_derivative(56, (.01,))
    fine, errors = cross_derivative(80, (.02, .01, .005))
    print(f"  predicted={fine:.8f}, order-refinement change={abs(fine-coarse):.2e}")
    assert abs(fine-coarse) < .001*abs(fine) and errors[-1] < .001*abs(fine)
    assert errors[2] < .5*errors[1] < .21*errors[0]
    log_control()
