"""3D Frobenius determinant versus the azimuthal derivative of far-field intensity."""

import numpy as np


K = 1.4
D = np.array([0.0, 0.0, 1.0])
RADIUS = 0.65
CENTERS = np.array([[-1.2, 0.0, 0.0], [1.2, 0.0, 0.0]])


def sphere_grid(count, offset=0.0):
    t = np.arange(count) + .5
    z = 1 - 2 * t / count
    phi = np.pi * (3 - np.sqrt(5)) * t + offset
    rho = np.sqrt(1 - z*z)
    return np.column_stack((rho * np.cos(phi), rho * np.sin(phi), z))


def surfaces(count, radius, offset=0.0):
    n = sphere_grid(count, offset)
    return np.vstack([center + radius * n for center in CENTERS]), np.tile(n, (2, 1))


def trace_matrix(x, n, sources):
    delta = x[:, None] - sources
    r = np.linalg.norm(delta, axis=-1)
    kernel = np.exp(1j * K * r) / r
    dn = np.einsum("imj,ij->im", delta, n) / r
    return dn * kernel * (1j * K - 1/r)


def trace_rhs(x, n):
    return -(1j * K) * np.exp(1j * K * (x @ D)) * (n @ D)


def solve(count):
    sources, _ = surfaces(count, RADIUS * .55)
    x, n = surfaces(3 * count, RADIUS, .17)
    coeff = np.linalg.lstsq(trace_matrix(x, n, sources), trace_rhs(x, n), rcond=1e-13)[0]
    test, normal = surfaces(3 * count + 13, RADIUS, 1.81)
    residual = np.max(abs(trace_matrix(test, normal, sources) @ coeff - trace_rhs(test, normal))) / K
    return sources, coeff, residual


def limit(sources, coeff, w):
    weights = coeff * np.exp(-1j * K * (sources @ w))
    a = weights.sum()
    dphi = -1j * K * (weights @ (sources @ np.cross(D, w)))
    return (w @ D - 1) * (a.conjugate() * dphi).real


def determinant(sources, coeff, w, distance):
    x = distance * w
    vec = x - sources
    r = np.linalg.norm(vec, axis=1)
    eta = vec / r[:, None]
    g = coeff * np.exp(1j * K * r) / r
    first = 1j * K - 1/r
    grad = (g * first) @ eta
    hess = eta.T @ (eta * (g * (first**2 + 1/r**2 - first/r))[:, None])
    hess += np.eye(3) * (g @ (first/r))
    sigma = 1 / (1j * K * np.exp(1j * K * (x @ D)))
    z = D + sigma * grad
    dz = sigma * (hess - 1j * K * np.outer(grad, D))
    bracket = dz.imag @ z.real - dz.real @ z.imag
    return np.cross(z.real, z.imag) @ bracket


def verify(sources, coeff, label):
    w = np.array([.5, .5, np.sqrt(.5)])
    target = limit(sources, coeff, w)
    scaled = [r**3 * determinant(sources, coeff, w, r) for r in (20., 100., 500., 2500., 10000.)]
    print(f"{label}: predicted limit={target:.9g}; r^3*det at 20,100,500,2500,10000: "
          f"{[round(float(v), 9) for v in scaled]}")
    assert abs(target) > 1e-4 and abs(scaled[-1]/target - 1) < .008
    return target


if __name__ == "__main__":
    # Exact outgoing controls: a shifted point source has angular phase but
    # constant intensity, while two sources also interfere in intensity.
    w = np.array([.5, .5, np.sqrt(.5)])
    source = np.array([[.7, -.3, .2]])
    assert abs(limit(source, np.ones(1), w)) < 1e-14
    assert abs(100**3 * determinant(source, np.ones(1), w, 100)) < 1e-10
    verify(CENTERS, np.array([.7, .4 + .1j]), "Exact two sources")
    targets, residuals = [], []
    for count in (64, 144):
        points, coeff, residual = solve(count)
        print(f"Two hard spheres, {count} sources per sphere: held-out normal residual={residual:.2e}")
        targets.append(verify(points, coeff, "Sphere approximation"))
        residuals.append(residual)
    assert residuals[1] < residuals[0] and residuals[1] < .02
    np.testing.assert_allclose(*targets, rtol=.015)
