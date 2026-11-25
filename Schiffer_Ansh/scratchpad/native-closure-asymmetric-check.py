"""One-wave closure product on an asymmetric soft body. Requires NumPy.

Physical outgoing fundamental-solution collocation. Independent boundary
residuals and a second discretization are diagnostics, not interval bounds.
"""
import numpy as np
from runpy import run_path
from pathlib import Path

grid_points = run_path(str(Path(__file__).with_name("phaseless-ellipsoid-nine-points.py")))["spherical_grid"]


def surface(n, m, phase):
    u = grid_points(n, m, phase)
    radius = 1 + .065*np.real((u[:, 0]+1j*u[:, 1])**3)
    return radius[:, None]*u


def experiment(n):
    boundary = surface(n+6, 2*n+11, .39)
    validation = surface(n+9, 2*n+17, .22)
    sources = .62*grid_points(n, 2*n+1, .07)
    radii = np.linalg.norm(boundary[:,None]-sources, axis=2)
    check = np.linalg.norm(validation[:,None]-sources, axis=2)
    e = np.eye(3)
    dirs = np.array([(.6,.8,0),(-.6,-.8,0),e[0],-e[0],e[1],-e[1]])
    weights = np.array([5,-5,-3,3,-4,4])
    d = np.array([1,2,-2])/3
    translated = np.array([502.13,-702.12,95.34])
    zero = np.linalg.lstsq(1/radii, -np.ones(len(boundary)), rcond=1e-13)[0]
    prob = zero/zero.sum()
    projections = (sources - prob @ sources) @ dirs.T
    static = (prob @ (projections**3)) @ weights / 2
    print(f"grid {n}, equivalent static harmonic combination {static:.9f}")
    errors = []
    for k in (.32,.16,.08):
        charge = np.linalg.lstsq(np.exp(1j*k*radii)/radii,
                                 -np.exp(1j*k*(boundary @ d)), rcond=1e-13)[0]
        residual = np.max(np.abs(np.exp(1j*k*(validation @ d)) +
                                 (np.exp(1j*k*check)/check) @ charge))
        pattern = np.exp(-1j*k*(dirs @ sources.T)) @ charge
        centered = np.prod(pattern**weights)
        moved = np.prod((np.exp(1j*k*((d-dirs) @ translated))*pattern)**weights)
        result = (3*np.log(centered)/(1j*k**3)).real
        errors.append(abs(result-static))
        print(f"k {k:.2f}, third moment {result:.9f}, residual {residual:.3e}, "
              f"translation discrepancy {abs(moved-centered):.3e}")
        assert abs(moved-centered) < 2e-11 and residual < .005
    assert abs(static) > .1 and all(a > b for a,b in zip(errors,errors[1:]))


if __name__ == "__main__":
    for n in (11,15):
        experiment(n)
