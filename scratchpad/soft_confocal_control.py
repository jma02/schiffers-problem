"""Independent angular, trace-kernel and local-rank controls for soft pockets."""

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import hankel1, jn_zeros, jv, sph_harm_y


def kernel_defect(x, angle, h=0.001):
    unit = np.column_stack((np.cos(angle), np.sin(angle)))
    marks = x(angle)

    def kernel_step(step):
        z = angle + step
        other = np.column_stack((np.cos(z), np.sin(z)))
        tt = np.cos((marks - x(z)) @ unit.T).mean(axis=1)
        ts = np.cos((other - unit) @ marks.T).mean(axis=1)
        return tt - ts

    return -2 * np.mean(kernel_step(h) + kernel_step(-h)) / h**2


def boundary_kernel():
    n, mode = 192, 7
    t = np.arange(n) * 2 * np.pi / n
    circle = lambda a: np.column_stack((np.cos(a), np.sin(a)))
    matrix = np.array([[2.1, 0.35], [0.35, 1.1]])
    ellipsoid = lambda a: circle(a) @ matrix
    # A nonlinear parametrisation of the same ellipse breaks normality.
    reparam = lambda a: ellipsoid(a + 0.15 * np.sin(2 * a))
    ripple = lambda a: (1 + np.cos(mode * a)[:, None] / mode) * circle(a)
    for label, shape, expected in (("ellipse", ellipsoid, 0.),
                                   ("same ellipse reparametrised", reparam, None),
                                   ("radial ripple", ripple, 0.5)):
        marks = shape(t)
        T = np.exp(1j * marks @ circle(t).T) / n
        comm = np.linalg.norm(T @ T.conj().T - T.conj().T @ T)
        freqs = np.fft.fftfreq(n) * n
        derivative = np.fft.ifft(1j * freqs[:, None] * np.fft.fft(marks, axis=0), axis=0)
        energy = np.mean(np.sum(abs(derivative)**2 - marks**2, axis=1))
        from_kernel = kernel_defect(shape, t)
        assert abs(from_kernel - energy) < 1e-5
        if expected is not None:
            assert abs(energy - expected) < 1e-12
        if label == "ellipse":
            assert comm < 1e-12
        else:
            assert comm > 1e-4
        print(f"{label}: commutator={comm:.3e}, diagonal defect={from_kernel:.7f}")


def disk_rank():
    # Independent separated disk series; the physical total is not a pocket mode.
    orders = np.arange(31)
    eps = 2 - (orders == 0)
    a = 1.7
    angles = np.linspace(0, 2 * np.pi, 123, endpoint=False)
    radii = np.linspace(2.2, 4.1, 7)
    radial = eps * 1j**orders * (
        jv(orders, radii[:, None])
        - hankel1(orders, radii[:, None]) * jv(orders, a) / hankel1(orders, a))
    cols = []
    for h in range(4):
        derivative = radial @ (orders[:, None]**h * np.cos(orders[:, None] * angles + h*np.pi/2))
        cols.extend((derivative.real.ravel(), derivative.imag.ravel()))
    X = np.array(cols).T
    sv = np.linalg.svd(X / np.linalg.norm(X, axis=0), compute_uv=False)
    assert sv[-1] > 1e-3
    q = jn_zeros(1, 1)[0]
    disk_mode = jv(1, radii[:, None] * q / 5)
    separated = np.array([(disk_mode * np.cos(angles + (h + j) * np.pi/2)).ravel()
                          for h in range(4) for j in range(2)]).T
    assert np.linalg.matrix_rank(separated, tol=1e-10) == 2
    print(f"rotation jets: physical rank=8, smallest normalised singular value={sv[-1]:.5f}; "
          "disk doublet rank=2")


def spherical_mesh():
    z, w = np.polynomial.legendre.leggauss(44)
    longitude = np.arange(92) * 2 * np.pi / 92
    z, lon = np.broadcast_arrays(z[:, None], longitude)
    weights = np.broadcast_to(w[:, None] / (2 * len(longitude)), z.shape).ravel()
    z, lon = z.ravel(), lon.ravel()
    ring = np.sqrt(1 - z*z)
    return np.column_stack((ring*np.cos(lon), ring*np.sin(lon), z)), weights, np.arccos(z), lon


def triaxial(level):
    a = np.array([0., 4., 11.])
    directions, w, lat, lon = spherical_mesh()
    # Principal-reflection symmetry of the positive ground state only.
    degrees = [(l, m) for l in range(0, level+1, 2) for m in range(0, l+1, 2)]
    Y = np.column_stack([sph_harm_y(l, m, lat, lon).real * np.sqrt(4*np.pi*(1 + (m != 0)))
                         for l, m in degrees])
    M = np.diag([l*(l+1) for l, _ in degrees]) + Y.T @ (
        (w * (directions**2 @ a))[:, None] * Y)
    eigenvalues, column = eigh(M, subset_by_index=(0, 0))
    ground = Y @ column[:, 0]
    ground *= np.sign(w @ ground)
    assert min(ground) > 0.25
    charge = w * ground
    # The boundary field below is computed by direct plane-wave quadrature,
    # not by assuming it separates on the radial levels.
    def axis(r):
        return np.cos(r * directions[:, 0]) @ charge

    grid = np.arange(0.5, 13., 0.2)
    roots = [brentq(axis, r, s) for r, s in zip(grid[:-1], grid[1:]) if axis(r)*axis(s) < 0][:2]
    assert len(roots) == 2
    j = np.arange(97) + 0.5
    z = 1 - 2*j/97
    phase = j * np.pi * (3 - np.sqrt(5))
    marks = np.column_stack((np.sqrt(1-z*z)*np.cos(phase), np.sqrt(1-z*z)*np.sin(phase), z))
    residual = max(np.max(abs(np.cos((marks*np.sqrt(a+r*r)) @ directions.T) @ charge))
                   for r in roots)
    wrong_axes = marks * np.sqrt(a[::-1] + roots[0]**2)
    negative = max(abs(np.cos(wrong_axes @ directions.T) @ charge))
    assert negative > 0.05
    print(f"triaxial degree {level}: ground={eigenvalues[0]:.8f}, short radii="
          f"{roots[0]:.8f}, {roots[1]:.8f}, held-out wall={residual:.2e}, "
          f"axes exchanged={negative:.3f}")
    return np.array(roots), residual


if __name__ == "__main__":
    boundary_kernel()
    disk_rank()
    coarse, coarse_residual = triaxial(6)
    fine, fine_residual = triaxial(14)
    assert max(abs(coarse - fine)) < 1e-4
    assert fine_residual < 1e-10 and coarse_residual > 100 * fine_residual
