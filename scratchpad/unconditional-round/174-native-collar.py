"""Verify the planar near-full radius-ten disk example in 174-native-collar.md."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import soft_disk_cert as disk
from soft_disk_cert_ia import Cx, Iv, PI, bessel_all, dn

RADIUS = 10.0
GUARD = 12.5
FAR = 160.0
MARGIN = Iv(1) / 160


def propagation_factor():
    """Bound both positive Hankel series in the L1 rim estimate."""
    order = 64
    j, y = bessel_all(Iv(np.array([RADIUS])), order)
    inverse = Iv(1) / Iv(Cx(j, y).abslo()[:, 0])
    j, y = bessel_all(Iv(np.array([GUARD])), order)
    ratio = Iv(Cx(j, y).absup()[:, 0]) * inverse
    inv_step = Iv(1) / (Iv(2 * order) / RADIUS - 1)
    ratio_step = (Iv(2 * order) / GUARD + 1) * inv_step
    assert inv_step.hi < 1 and ratio_step.hi < 1

    inv_sum = 2 * inverse[order] * inv_step / (1 - inv_step)
    ratio_sum = 2 * ratio[order] * ratio_step / (1 - ratio_step)
    for j in range(order + 1):
        multiplicity = 1 if j == 0 else 2
        inv_sum = inv_sum + multiplicity * inverse[j]
        ratio_sum = ratio_sum + multiplicity * ratio[j]
    return inv_sum * ratio_sum / (PI * RADIUS).sqr()


def pressure_cover():
    """Certify the full polar shell and count every box tested."""
    assert disk.far_bound(RADIUS, RADIUS, [FAR])[0] < 15 / 16
    edges_r = np.linspace(GUARD - RADIUS, FAR - RADIUS, 17)
    edges_t = np.linspace(0.0, disk.THMAX, 33)
    r, t = np.meshgrid((edges_r[1:] + edges_r[:-1]) / 2,
                       (edges_t[1:] + edges_t[:-1]) / 2)
    r, t = r.ravel(), t.ravel()
    dr = np.full_like(r, (edges_r[1] - edges_r[0]) / 2)
    dt = np.full_like(t, (edges_t[1] - edges_t[0]) / 2)
    count = 0
    for _ in range(25):
        _, terms, lower, _, _, _ = disk.eval_boxes(
            np.full_like(r, RADIUS), np.zeros_like(r), r, dr, t, dt,
            force_value=True,
        )
        count += len(r)
        keep = ~(dn(lower) > MARGIN.hi)
        if not np.any(keep):
            return count
        r, dr, t, dt = (v[keep] for v in (r, dr, t, dt))
        radial = terms[0, keep] >= terms[1, keep]
        dr = np.where(radial, dr / 2, dr)
        dt = np.where(radial, dt, dt / 2)
        r = np.concatenate((r - dr * radial, r + dr * radial))
        t = np.concatenate((t - dt * ~radial, t + dt * ~radial))
        dr, dt = np.tile(dr, 2), np.tile(dt, 2)
    raise AssertionError("Pressure subdivision did not close")


if __name__ == "__main__":
    # J_0(9/4)>0 and J_1>0 before 9/4 by the alternating series.
    z = (Iv(9) / 8).sqr()
    assert (1 - z + z.sqr() / 4 - z.sqr() * z / 36).lo > 0
    c = Iv(9) / 8  # bounds 17/(pi*j_01^2)
    m = Iv(1) / 400
    d = 3 * c * m / (1 - 32 * c * m / RADIUS**2)
    s = 2 * d / RADIUS + 2 * d.sqrt()
    robin = (1 - d) / s
    extra_length = 1 / (robin + Iv(1) / (2 * RADIUS))
    spectral_floor = (PI / (GUARD - RADIUS + extra_length)).sqr()
    spectral_floor = spectral_floor - Iv(1) / (4 * RADIUS**2)
    factor = propagation_factor()
    error = m * (1 + 2 * d.sqrt() / RADIUS).sqr() / (1 - d) * factor
    assert error.hi < MARGIN.lo and spectral_floor.lo > 1
    assert factor.hi < (Iv(180751) / 100000).lo
    assert error.hi < (Iv(4727) / 1000000).lo
    assert spectral_floor.lo > (Iv(1366) / 1000).hi
    count = pressure_cover()
    print(f"Disk pressure > 1/160 outside r=12.5 ({count} boxes).")
    print("Rim propagation factor < 1.80751.")
    print("Pressure perturbation < 0.004727.")
    print("Robin collar lower bound > 1.366.")
