"""Polish low current moments with the physical outgoing plane wave at every step."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import jv, jvp
from counterexample_combined_layer_check import Scattering, grid
from counterexample_peripheral_band_audit import central_coefficients
from counterexample_moving_owner_control import Moving, physical_geometry, right_step
from counterexample_peripheral_mode_null import Constraints
from counterexample_peripheral_shapes import FIRST_DIPOLE, wall_basis


def physical(record, n, t, offset):
    curves, wall, k, alpha = physical_geometry(record, n, offset)
    sol = Scattering(curves, k, alpha)
    mm, c = central_coefficients(sol, 48)
    z = abs(wall(t)) * k
    A = np.exp(1j * t[:, None] * mm) * c
    for _ in range(7):
        u = (A * jv(mm, z[:, None])).sum(axis=1)
        v = (A * jvp(mm, z[:, None])).sum(axis=1)
        v2 = (A * jvp(mm, z[:, None], 2)).sum(axis=1)
        dz = (u.conj() * v).real / (abs(v) ** 2 + (u.conj() * v2).real)
        z -= dz
        if max(abs(dz)) < 2e-15:
            break
    u = (A * jv(mm, z[:, None])).sum(axis=1)
    v = (A * jvp(mm, z[:, None])).sum(axis=1)
    s = (v.conj() * u).imag / abs(v)
    idx = np.fft.fftfreq(len(t), 1 / len(t))
    zp = np.fft.ifft(1j * idx * np.fft.fft(z)).real
    vp = np.fft.ifft(1j * idx * np.fft.fft(v))
    F = (z + zp**2 / z) * abs(v) * s + (zp / z) * (vp / v).imag * s * s
    g = A @ jv(mm, 1.84)
    sv = np.linalg.svd([g.real, g.imag], compute_uv=False)
    return F, s, z, (np.mean(abs(g) ** 2) ** 0.5, sv[1] / sv[0])


def polish(a):
    initial = json.loads(a.input.read_text())[0]
    model = Moving(initial, a.jac_nodes, a.shape_degree)
    x = np.zeros(model.outer)
    wall = np.array(initial["wall"])
    d = (len(wall) - 1) // 2
    stub = np.r_[wall[:19], wall[1 + d : 1 + d + 18]]
    test = Constraints(model, stub, list(range(1, a.low + 1)), weighted=True)
    r = dict(initial)
    for j, n in enumerate(a.nodes):
        F, s, z, guard = physical(r, n, test.t, 0.287 + 0.153 * (j % 4))
        test.evaluate(x)
        res = test.test @ F
        dx, cond = right_step(test.J, np.r_[np.zeros(4), -res])
        print(
            "mesh, true RMS, peak, low flux, step, guard, conditioning",
            n,
            np.mean(s * s) ** 0.5,
            max(abs(s)),
            max(abs(res)),
            max(abs(dx)),
            guard,
            cond,
            flush=True,
        )
        if j == len(a.nodes) - 1:
            break
        if max(abs(dx)) > a.max_step:
            raise RuntimeError("physical correction beyond linear neighborhood")
        x += dx
        motions, coeff = model.states(x)
        r.update(
            family="moving-ring",
            fill=initial.get("fill", 0.8),
            wavenumber=model.k,
            incidence=model.alpha,
            outer=coeff.tolist(),
            motions=motions.tolist(),
        )
    t = grid(729, 0.491)
    F, s, z, guard = physical(r, a.nodes[-1], t, 0.419)
    w = np.linalg.lstsq(wall_basis(t, a.fit_degree), z - FIRST_DIPOLE, rcond=None)[0]
    r["wall"] = w.tolist()
    a.output.write_text(json.dumps([r], indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--nodes", type=int, nargs="+", default=[276, 320, 360])
    cli.add_argument("--jac-nodes", type=int, default=176)
    cli.add_argument("--shape-degree", type=int, default=8)
    cli.add_argument("--low", type=int, default=14)
    cli.add_argument("--max-step", type=float, default=0.002)
    cli.add_argument("--fit-degree", type=int, default=45)
    polish(cli.parse_args())
