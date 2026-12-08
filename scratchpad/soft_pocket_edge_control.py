"""Dirichlet doublet pinning on a conformal disk, independently by a Ritz pencil."""

import numpy as np
from scipy.linalg import eigh, solve
from scipy.optimize import root
from scipy.special import jn_zeros, jv


def disk_pencil(degree, radial):
    q = jn_zeros(1, 1)[0]
    z, wr = np.polynomial.legendre.leggauss(40)
    r = (1+z[:, None])/2
    theta = 2*np.pi*np.arange(128)/128
    w = (r*np.exp(1j*theta)).ravel()
    sqrt_weight = np.sqrt(wr[:, None]*r*np.pi/len(theta))
    columns, diagonal, dipoles = [], [], []
    for n in range(degree+1):
        for index, j in enumerate(jn_zeros(n, radial)):
            norm = np.sqrt(np.pi*(2 if n == 0 else 1)/2)*abs(jv(n+1, j))
            for angular in ([np.cos(n*theta)] if not n else [np.cos(n*theta), np.sin(n*theta)]):
                if n == 1 and index == 0:
                    dipoles.append(len(columns))
                columns.append((sqrt_weight*jv(n, j*r)*angular/norm).ravel())
                diagonal.append(j*j)
    basis = np.array(columns).T
    order = dipoles + [j for j in range(len(diagonal)) if j not in dipoles]
    basis, diagonal = basis[:, order], np.array(diagonal)[order]
    assert np.linalg.norm(basis.T @ basis-np.eye(len(order))) < 1e-11
    R, eps = 1.13, 0.08
    ns = 2**np.arange(1, 10)
    perturbation = (1+0.6j)*sum(4.**(-j)*n/R*(w/R)**(n-1)
                                 for j, n in enumerate(ns, 1))

    def pencil(b, size, full=False):
        derivative = 1 + b[0] + 3*(b[1]+1j*b[2])*w**2 + size*perturbation
        mass = basis.T @ ((abs(derivative)**2)[:, None]*basis)
        if full:
            return eigh(np.diag(diagonal), mass, eigvals_only=True, subset_by_index=(0, 4))
        g = np.diag(diagonal)-q*q*mass
        small = g[:2, :2]-g[:2, 2:] @ solve(g[2:, 2:], g[2:, :2], assume_a='sym')
        return small[0, 0], small[1, 1], small[0, 1]

    delta = 1e-5
    cols = [(np.array(pencil(delta*d, 0))-pencil(-delta*d, 0))/(2*delta) for d in np.eye(3)]
    expected = q*q*np.array([[-2, -1, 0], [-2, 1, 0], [0, 0, 1]])
    jac_error = np.max(abs(np.array(cols).T-expected))
    assert jac_error < 1e-6
    sol = root(pencil, np.zeros(3), args=(eps,), tol=1e-10)
    assert sol.success
    values = pencil(sol.x, eps, full=True)
    unpinned = pencil(np.zeros(3), eps, full=True)
    assert max(abs(values[1:3]-q*q)) < 1e-10 and values[3]-q*q > 5
    assert unpinned[2]-unpinned[1] > 0.001
    print(f"Ritz modes {len(order)}: control={sol.x}, unpinned split={np.diff(unpinned[1:3])[0]:.5f}, "
          f"pinned error={max(abs(values[1:3]-q*q)):.2e}, Hadamard error={jac_error:.2e}")
    return sol.x


def natural_edge():
    # Finite sums illustrate, but cannot prove, the natural boundary.
    R = 1.13
    values = []
    for count in (6, 12, 24):
        j = np.arange(1, count+1)
        n = 2.**j
        amplitude = 4.**(-j)*n*(n-1)/R**2
        values.append((sum(amplitude), sum(amplitude*(1/R**2)**(n-2))))
    assert values[-1][0] > 3*values[0][0] and abs(values[-1][1]-values[0][1]) < 1e-10
    angles = 2*np.pi*np.arange(123)/123
    w = np.exp(1j*angles)
    H = 2*sum((w/R)**(2**j)*4.**(-j) for j in range(1, 14)).real
    wall = w*np.exp(0.03j*H)
    trace = max(abs(jv(1, jn_zeros(1, 1)[0]*abs(wall))*np.cos(np.angle(wall))))
    assert trace < 1e-14
    print("outer/reflected second derivatives:", [(round(float(a), 5), round(float(b), 5)) for a, b in values])
    print(f"two-sided reparametrised circle: entire dipole boundary error={trace:.2e}")


if __name__ == "__main__":
    coarse = disk_pencil(5, 2)
    fine = disk_pencil(8, 4)
    assert max(abs(coarse-fine)) < 2e-4
    natural_edge()
