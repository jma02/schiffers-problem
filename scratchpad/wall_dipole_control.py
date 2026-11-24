"""Flux, reciprocity and continuation controls for the wall-dipole test (k=1)."""

import numpy as np
from scipy.special import h1vp, hankel1, jvp


def directions(theta):
    return np.stack((np.cos(theta), np.sin(theta)), axis=-1)


def disk_dipoles(x, normals, marks, a, b, order):
    """Point dipoles at a*marks in the exterior of the radius-b hard disk."""
    dr = x[:, None, :] - a * marks
    dist = np.linalg.norm(dr, axis=-1)
    e = dr / dist[:, :, None]
    ep = np.einsum("smj,mj->sm", e, marks)
    en = np.einsum("smj,sj->sm", e, normals)
    pn = normals @ marks.T
    h = hankel1(1, dist)
    value = 0.25j * h * ep
    conormal = 0.25j * (h1vp(1, dist) * ep * en + h * (pn - ep * en) / dist)

    r = np.linalg.norm(x, axis=-1)
    radial = x / r[:, None]
    tangent = np.stack((-radial[:, 1], radial[:, 0]), axis=-1)
    angle = np.arctan2(x[:, 1], x[:, 0])[:, None] - np.arctan2(marks[:, 1], marks[:, 0])
    n = np.arange(order + 1)
    coeff = -0.25j * (2 - (n == 0)) * jvp(n, b) * (h1vp(n, a) / h1vp(n, b))
    cs = np.cos(n[:, None, None] * angle)
    sn = np.sin(n[:, None, None] * angle)
    modal = coeff[:, None] * hankel1(n[:, None], r)
    value += np.einsum("ns,nsm->sm", modal, cs)
    radial_d = np.einsum("ns,nsm->sm", coeff[:, None] * h1vp(n[:, None], r), cs)
    angular_d = -np.einsum("ns,nsm->sm", n[:, None] * modal, sn) / r[:, None]
    conormal += (np.sum(radial * normals, axis=-1)[:, None] * radial_d
                 + np.sum(tangent * normals, axis=-1)[:, None] * angular_d)
    return value, conormal


def flux_and_far_field():
    a, b, q = 2.4, 1.2, 5
    marks = directions(2 * np.pi * np.arange(q) / q)
    normals = directions(2 * np.pi * np.arange(128) / 128)
    radius = 0.23
    flux = []
    for mark in marks:
        x = a * mark + radius * normals
        v, dv = disk_dipoles(x, normals, marks, a, b, 32)
        axial = normals @ mark
        phi = np.sin(radius * axial)
        dphi = np.cos(radius * axial) * axial
        flux.append(2 * np.pi * radius * np.mean(v * dphi[:, None] - dv * phi[:, None], axis=0))
    flux = np.array(flux)
    error = np.max(abs(flux - np.eye(q)))
    assert error < 2e-12

    # Independent incidence calculation: take the radial derivative of each
    # physical total plane wave at the marks instead of differentiating Green's kernel.
    angles = np.array([0.28, 0.94, 1.82, 3.86, 4.61, 5.64])
    omega = directions(angles)
    n = np.arange(37)
    alpha = angles[:, None] + np.pi - np.arctan2(marks[:, 1], marks[:, 0])
    inc = -1j * (omega @ marks.T) * np.exp(-1j * a * (omega @ marks.T))
    c = -(2 - (n == 0)) * 1j ** n * jvp(n, b) * (h1vp(n, a) / h1vp(n, b))
    reciprocal = (inc + np.einsum("n,nsm->sm", c, np.cos(n[:, None, None] * alpha)))
    reciprocal *= np.exp(1j * np.pi / 4) / np.sqrt(8 * np.pi)
    far_radius = 100000.
    v, _ = disk_dipoles(far_radius * omega, omega, marks, a, b, 32)
    far_error = np.max(abs(np.sqrt(far_radius) * np.exp(-1j * far_radius) * v - reciprocal))
    assert far_error < 1e-5

    # Finite angular cancellations are possible for a synthesized dipole source.
    _, s, vh = np.linalg.svd(reciprocal[:q - 1], full_matrices=True)
    coeff = vh[-1].conj()
    assert s[-1] > 0.05 and np.linalg.norm(reciprocal[:q - 1] @ coeff) < 1e-12
    assert np.linalg.norm(reciprocal[q - 1:] @ coeff) > 0.01
    assert np.linalg.norm(flux @ coeff) > 1 - 1e-12
    print(f"five dipoles: flux error {error:.2e}, reciprocity far-radius error {far_error:.2e}")
    print(f"four exact angular cancellations: held-out norm {np.linalg.norm(reciprocal[q-1:] @ coeff):.6f}")


def annulus_checks():
    for l in (8, 16, 32, 64):
        # Pure outgoing harmonic with exactly 2*l real angular zeros.
        r, outer = 2., 4.
        trace = abs(hankel1(l, r))
        near = abs(hankel1(l, outer)) / trace
        factor = near / (r / outer) ** l
        assert 0.98 < factor < 1.7
        if l == 64:
            assert 1 < factor < 1.06
        print(f"m={2*l:3}, normalized far log10={np.log10(np.sqrt(2/np.pi)/trace):8.3f}, "
              f"outer trace / geometric rate={factor:.5f}")

    angles = 2 * np.pi * np.arange(257) / 257
    circle = np.exp(1j * angles)
    m, R = 31, 13.
    # Clustered roots exercise the annular maximum bound, not a uniform FFT grid.
    roots = np.exp(1j * np.r_[np.linspace(0.02, 0.07, 25), np.linspace(1., 5.8, 6)])
    ell = m // 2

    def polynomial(z):
        return z ** (-ell) * np.prod(z[:, None] - roots, axis=-1)

    # A rigorous lower bound for the boundary sup is its value at either chosen point.
    boundary_lower = max(abs(polynomial(np.array([-R + 0j, -1 / R + 0j]))))
    interior = max(abs(polynomial(circle)))
    log_bound = m * np.log(2 / (1 - 1/R)) - ell * np.log(R)
    assert np.log(interior / boundary_lower) < log_bound
    print(f"clustered zero bound: sampled ratio {interior/boundary_lower:.2e}, bound {np.exp(log_bound):.2e}")


if __name__ == "__main__":
    flux_and_far_field()
    annulus_checks()
