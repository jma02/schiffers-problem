"""Continue one native radial zero and test its conjugate Helmholtz germ."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import solve
from scipy.special import hankel1, hankel2, jv, jvp
from counterexample_moving_owner_control import physical_geometry
from counterexample_combined_layer_check import Scattering, grid
from counterexample_peripheral_band_audit import central_coefficients
from counterexample_peripheral_single_layer import single


def inspect(record, n, order, single_layer):
    offset = 0.241 + 0.00177 * n
    curves, wall, k, a = physical_geometry(record, n, offset)
    pts = np.concatenate([c.points for c in curves])
    wt = np.concatenate([c.weight for c in curves])
    q = None
    if single_layer:
        S = np.block([[single(v.points, b, k, v is b) for b in curves] for v in curves])
        q = (
            solve(S, -np.exp(1j * k * (pts * np.exp(-1j * a)).real), check_finite=False)
            * wt
        )
        m = np.arange(-order, order + 1)
        T = (
            hankel1(m, k * abs(pts)[:, None]) * np.exp(-1j * m * np.angle(pts)[:, None])
        ).T
        c = (1j**m) * np.exp(-1j * m * a) + 0.25j * T @ q
    else:
        m, c = central_coefficients(Scattering(curves, k, a), order)
    theta = np.r_[0, grid(36, 0.12)]
    base = np.exp(1j * theta)
    z = np.array(k * abs(wall(theta)), complex)
    svmin = np.inf
    drmax = 0
    for factor in np.linspace(1, 2.3, 53):
        t = base * factor
        A = t[:, None] ** m * c
        B = t[:, None] ** (-m) * c.conj()
        prev = z.copy()
        for _ in range(8):
            ub = (A * jv(m, z[:, None])).sum(axis=1)
            vb = (A * jvp(m, z[:, None])).sum(axis=1)
            dz = ub / vb
            z -= dz
            if max(abs(dz)) < 2e-15:
                break
        zz = jv(m, z[:, None])
        u = (A * zz).sum(axis=1)
        v = (B * zz).sum(axis=1)
        svmin = min(svmin, min(abs(vb)))
        drmax = max(drmax, max(abs(z - prev)))
        if any(abs(factor - w) < 1e-8 for w in [1, 1.5, 1.75, 2, 2.25, 2.3]):
            print(
                "layer,mesh,order,|t|; V(t real +), max over rays, max |U|, min U_z, maximum step",
                single_layer,
                n,
                order,
                round(factor, 3),
                v[0],
                max(abs(v)),
                max(abs(u)),
                svmin,
                drmax,
                flush=True,
            )
            if q is not None:
                f = z[0] * t[0] / k
                g = z[0] / (k * t[0])
                root = np.sqrt((f - pts) * (g - pts.conj()))
                phase = k * (np.exp(-1j * a) * f + np.exp(1j * a) * g) / 2
                ud = np.exp(1j * phase) + 0.25j * (hankel1(0, k * root) @ q)
                vd = np.exp(-1j * phase) - 0.25j * (hankel2(0, k * root) @ q.conj())
                print(
                    "direct continued layer, U, V; max characteristic radius/min owner radius",
                    ud,
                    vd,
                    max(abs(f), abs(g)) / min(abs(pts)),
                    flush=True,
                )


if __name__ == "__main__":
    ps = argparse.ArgumentParser(description=__doc__)
    ps.add_argument("record", type=Path)
    ps.add_argument("--nodes", type=int, nargs="+", default=[284, 342])
    ps.add_argument("--order", type=int, default=76)
    ps.add_argument("--single-layer", action="store_true")
    a = ps.parse_args()
    r = json.loads(a.record.read_text())[0]
    for n in a.nodes:
        inspect(r, n, a.order, a.single_layer)
