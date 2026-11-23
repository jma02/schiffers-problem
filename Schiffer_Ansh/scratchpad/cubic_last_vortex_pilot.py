"""Locate the radial turning point of one vortex curve as incidence varies."""

from pathlib import Path
import runpy
import numpy as np


root = next(p for p in Path(__file__).resolve().parents if (p / "cubic-vortex-ring-search.py").exists())
pilot = runpy.run_path(str(root / "cubic-vortex-ring-search.py"))
data = pilot["bank"]()


def signed_j(a, b):
    return np.imag(np.conj(a) * b)


def equations(v):
    X, Y, angle = v
    u, ux, uy, _, _, _, ua, _, _ = (arr.item() for arr in pilot["at"]((X+1j*Y)/16, angle, data))
    theta_derivative = X*uy - Y*ux
    return np.array([u.real, u.imag, signed_j(theta_derivative, ua)]), signed_j(16*ux, 16*uy)


if __name__ == "__main__":
    for guess in ((1.887, -6.3245, 5.017116), (2.580406, -5.965862, 5.133012)):
        v = np.array(guess) * np.array([16, 16, 1])
        for _ in range(24):
            residual, spatial = equations(v)
            if max(abs(residual)) < 1e-12:
                break
            diffs = np.diag([1e-4, 1e-4, 1e-6])
            jac = np.column_stack([(equations(v+dv)[0]-equations(v-dv)[0])/(2*dv.sum()) for dv in diffs])
            v -= np.linalg.solve(jac, residual)
        print("center, angle, radius, physical-coordinate signed spatial Jacobian, residual")
        print(v[:2]/16, v[2], np.linalg.norm(v[:2])/16, spatial, residual)
