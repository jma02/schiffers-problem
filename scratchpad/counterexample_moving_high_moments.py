"""Measure high flux harmonics with extended-precision polar evaluation.

The outgoing combined-field densities and their regular center coefficients
remain double precision. The Bessel series, radial minimization and angular
moment projection use the platform's long-double type. A stable high coefficient
can be detected beneath uncertainty in the low part of the field.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from counterexample_moving_owner_control import physical_geometry
from counterexample_combined_layer_check import Scattering
from counterexample_peripheral_band_audit import central_coefficients


def bessel(z, maximum):
    n = np.arange(maximum + 1)
    t = z[:, None] ** 2 / 4
    pref = np.ones((len(z), len(n)), dtype=np.longdouble)
    pref[:, 1:] = np.cumprod(z[:, None] / (2 * n[1:]), axis=1)
    term = np.ones_like(pref)
    summed = term.copy()
    for ell in range(1, 32):
        term *= -t / (ell * (n + ell))
        summed += term
    return pref * summed


def extended(record, nmesh, nt, offset, single_layer=False):
    curves, wall, k, a = physical_geometry(record, nmesh, offset)
    if single_layer:
        from scipy.linalg import solve
        from scipy.special import hankel1
        from counterexample_peripheral_single_layer import single

        z = np.concatenate([b.points for b in curves])
        wt = np.concatenate([b.weight for b in curves])
        m = np.arange(-54, 55)
        system = np.block(
            [[single(v.points, b, k, v is b) for b in curves] for v in curves]
        )
        q = solve(
            system, -np.exp(1j * k * (z * np.exp(-1j * a)).real), check_finite=False
        )
        T = (hankel1(m, k * abs(z)[:, None]) * np.exp(-1j * m * np.angle(z)[:, None])).T
        coeff = (1j**m) * np.exp(-1j * m * a) + T @ (0.25j * q * wt)
    else:
        sol = Scattering(curves, k, a)
        m, coeff = central_coefficients(sol, 54)
    pi = np.arccos(np.longdouble(-1))
    t = (
        np.arange(nt, dtype=np.longdouble)
        + np.longdouble(str(offset))
        + np.longdouble(".133")
    ) * (2 * pi / nt)
    angular = np.exp(np.clongdouble(1j) * t[:, None] * m) * coeff
    z = np.array(k * abs(wall(np.asarray(t, float))), dtype=np.longdouble)

    def fields(z):
        value = bessel(z, 56)

        def shift(h):
            i = m + h
            sign = np.where((i < 0) & (i % 2 != 0), -1, 1)
            return value[:, abs(i)] * sign

        b = shift(0)
        bp = (shift(-1) - shift(1)) / 2
        bpp = (shift(-2) - 2 * b + shift(2)) / 4
        u = (angular * b).sum(axis=1)
        v = (angular * bp).sum(axis=1)
        vv = (angular * bpp).sum(axis=1)
        ut = (angular * b * (np.clongdouble(1j) * m)).sum(axis=1)
        vt = (angular * bp * (np.clongdouble(1j) * m)).sum(axis=1)
        return u, v, vv, ut, vt

    for _ in range(8):
        u, v, vv, ut, vt = fields(z)
        den = abs(v) ** 2 + (u.conj() * vv).real
        step = (v.conj() * u).real / den
        z -= step
        if max(abs(step)) < np.finfo(np.longdouble).eps:
            break
    u, v, vv, ut, vt = fields(z)
    den = abs(v) ** 2 + (u.conj() * vv).real
    zp = -(v.conj() * ut + u.conj() * vt).real / den
    phip = ((vt + vv * zp) / v).imag
    s = (v.conj() * u).imag / abs(v)
    f = (z + zp * zp / z) * abs(v) * s + (zp / z) * phip * s * s
    mpos = np.arange(1, 49)
    h = 2 * np.mean(
        f[:, None] * np.exp(np.clongdouble(-1j) * t[:, None] * mpos), axis=0
    )
    low = sorted(range(26), key=lambda j: -abs(h[j]))[:4]
    tail = sorted(range(26, 48), key=lambda j: -abs(h[j]))[:7]
    print(
        "mesh, native RMS, flux RMS, mean",
        nmesh,
        float(np.mean(s * s) ** 0.5),
        float(np.mean(f * f) ** 0.5),
        float(np.mean(f)),
        flush=True,
    )
    for title, inds in [
        ("selected", low),
        ("26, 34", np.array([26, 34]) - 1),
        ("high modes", tail),
    ]:
        print(
            title,
            [(int(j + 1), float(h[j].real), float(h[j].imag)) for j in inds],
            flush=True,
        )


if __name__ == "__main__":
    c = argparse.ArgumentParser(description=__doc__)
    c.add_argument("input", type=Path)
    c.add_argument("--nodes", type=int, nargs="+", default=[268, 320, 360])
    c.add_argument("--angles", type=int, default=643)
    c.add_argument("--single-layer", action="store_true")
    a = c.parse_args()
    r = json.loads(a.input.read_text())[0]
    for j, n in enumerate(a.nodes):
        extended(r, n, a.angles + 8 * j, 0.399 + 0.157 * j, a.single_layer)
