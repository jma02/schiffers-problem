"""One-wave numerical check of ellipsoid shape recovery from nine amplitudes.

Run with NumPy. A fitted outgoing fundamental-solution field is checked on a
disjoint boundary grid. Numerical convergence here supplements the analytic proof.
"""
import numpy as np
from itertools import combinations


def spherical_grid(n_latitude, n_longitude, offset):
    z = np.polynomial.legendre.leggauss(n_latitude)[0]
    theta = 2 * np.pi * (np.arange(n_longitude) + offset) / n_longitude
    return np.array([(np.sqrt(1-v*v)*np.cos(t), np.sqrt(1-v*v)*np.sin(t), v)
                     for v in z for t in theta])


def run(grid):
    axes = np.array([1., .84, .70])
    # Rodrigues rotation about an oblique laboratory direction.
    v = np.array([1., 2., -1.]) / np.sqrt(6)
    cross = np.cross(v, np.eye(3)).T
    rotation = np.eye(3) + np.sin(.62)*cross + (1-np.cos(.62))*(cross @ cross)
    transform = (rotation*axes) @ rotation.T
    target = transform @ transform
    target -= np.trace(target)*np.eye(3)/3
    sites = .62 * spherical_grid(grid, 2*grid+1, .23) @ transform
    boundary = spherical_grid(grid+6, 2*grid+11, .62) @ transform
    holdout = spherical_grid(grid+9, 2*grid+15, .137) @ transform
    dist = np.linalg.norm(boundary[:,None]-sites, axis=2)
    testdist = np.linalg.norm(holdout[:,None]-sites, axis=2)
    d = np.array([1., -3., 2.])/np.sqrt(14.)
    pairs = list(combinations(range(3), 2))
    e = np.eye(3)
    dirs = np.array(list(e)+list(-e)+[(e[i]+e[j])/np.sqrt(2) for i,j in pairs])
    results = []
    for k in (.32, .16, .08):
        kernel = np.exp(1j*k*dist)/dist
        coeff = np.linalg.lstsq(kernel, -np.exp(1j*k*(boundary @ d)), rcond=1e-13)[0]
        residual = np.max(np.abs(np.exp(1j*k*(holdout @ d)) +
                                 (np.exp(1j*k*testdist)/testdist) @ coeff))
        pattern = np.exp(-1j*k*(dirs @ sites.T)) @ coeff
        ell = np.log(np.abs(pattern))
        mean = (ell[:3]+ell[3:6])/2
        odd = (ell[:3]-ell[3:6])/2
        estimated = np.diag(-6*(mean-mean.mean())/k**2)
        for l,(i,j) in enumerate(pairs, start=6):
            val = ell[l]-(odd[i]+odd[j])/np.sqrt(2)-(mean[i]+mean[j])/2
            estimated[i,j] = estimated[j,i] = -6*val/k**2
        err = np.linalg.norm(estimated-target)
        print(f"grid {grid}, k {k:.2f}, boundary residual {residual:.3e}, "
              f"shape error {err:.6g}, error / k^2 {err/k**2:.6f}")
        results.append((err, residual))
    return results


if __name__ == "__main__":
    for grid in (11, 15):
        checks = run(grid)
        assert max(res for _,res in checks) < .005
        assert all(fine < .34*coarse for (fine,_),(coarse,_) in zip(checks[1:],checks))
