"""Audit flux moments on held-out rays using a combined-field Nyström solution."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import hankel1, h1vp, jv, jvp, jn_zeros
from counterexample_combined_layer_check import Scattering, candidate_geometry, grid
from counterexample_all_radius_wall_search import wall_basis


def central_coefficients(solution, order):
    m = np.arange(-order, order + 1)
    k = solution.k
    c = (1j**m) * np.exp(-1j * m * solution.alpha)
    for curve, density in zip(solution.boundaries, solution.densities):
        y = curve.points
        R = abs(y)
        az = y / R
        normal = curve.normal * az.conj()
        h = hankel1(m, k * R[:, None])
        hp = h1vp(m, k * R[:, None])
        angular = np.exp(-1j * np.angle(y)[:, None] * m)
        integrand = (
            k * hp * normal.real[:, None]
            - (1j * m[None, :] * normal.imag[:, None] / R[:, None] + 1j * k) * h
        ) * angular
        c += 0.25j * integrand.T @ (density * curve.weight)
    return m, c


def examine(record, n, moment_band, angles, offset, fit_degree=None, count_roots=False):
    curves, existing, k, alpha = candidate_geometry(record, n, offset)
    solution = Scattering(curves, k, alpha)
    m, c = central_coefficients(solution, 53)
    t = grid(angles, offset + 0.171)
    z = abs(existing(t)) * k
    angular = np.exp(1j * t[:, None] * m) * c
    for _ in range(8):
        u = np.sum(angular * jv(m, z[:, None]), axis=1)
        v = np.sum(angular * jvp(m, z[:, None]), axis=1)
        d2 = np.sum(angular * jvp(m, z[:, None], 2), axis=1)
        step = np.real(v.conj() * u) / (abs(v) ** 2 + np.real(u.conj() * d2))
        z -= step
        if max(abs(step)) < 5e-15:
            break
    u = np.sum(angular * jv(m, z[:, None]), axis=1)
    v = np.sum(angular * jvp(m, z[:, None]), axis=1)
    s = (v.conj() * u).imag / abs(v)
    fq = np.fft.fftfreq(len(t), 1 / len(t))
    zp = np.fft.ifft(1j * fq * np.fft.fft(z)).real
    vp = np.fft.ifft(1j * fq * np.fft.fft(v))
    w = (z + zp**2 / z) * abs(v) * s + (zp / z) * np.imag(vp / v) * s**2
    wt = np.fft.rfft(w) / len(w)
    wt[1:] *= 2
    sp = abs(wt) ** 2
    sp[1:] /= 2
    guard = np.exp(1j * t[:, None] * m) @ (c * jv(m, 1.84))
    svals = np.linalg.svd(np.array([guard.real, guard.imag]), compute_uv=False)
    fixed = solution.total(existing(t[::13]))
    model = np.sum(angular[::13] * jv(m, (k * abs(existing(t[::13])))[:, None]), axis=1)
    peak = np.argsort(sp)[-5:][::-1]
    print(
        "combined order, rays, guard and ratio, physical signed RMS/peak, flux mean, maximum complex harmonic amplitude in band, unweighted fitted-wall RMS, expansion check",
        n,
        angles,
        np.mean(abs(guard) ** 2) ** 0.5,
        svals[1] / svals[0],
        np.mean(s**2) ** 0.5,
        max(abs(s)),
        abs(wt[0]),
        max(abs(wt[1 : moment_band + 1])),
        np.mean(abs(fixed) ** 2) ** 0.5,
        max(abs(fixed - model)),
        flush=True,
    )
    print(
        "weighted dominant modes/power",
        [(int(i), float(sp[i] / sp.sum())) for i in peak],
        flush=True,
    )
    print("flux harmonic 26 amplitude", abs(wt[26]), flush=True)
    if count_roots:
        from scipy.optimize import brentq

        positions = []

        def native(ray, guess):
            coeff = c * np.exp(1j * m * ray)
            x = guess
            for _ in range(7):
                u = coeff @ jv(m, x)
                dv = coeff @ jvp(m, x)
                d2 = coeff @ jvp(m, x, 2)
                move = np.real(dv.conj() * u) / (abs(dv) ** 2 + np.real(u.conj() * d2))
                x -= move
                if abs(move) < 1e-15:
                    break
            u = coeff @ jv(m, x)
            dv = coeff @ jvp(m, x)
            dt = (1j * m * coeff) @ jv(m, x)
            return (
                np.imag(dv.conj() * u) / abs(dv),
                x,
                np.imag(dv.conj() * dt) * k * k / x,
            )

        for i in range(len(t)):
            j = (i + 1) % len(t)
            if s[i] * s[j] >= 0:
                continue
            lo, hi = t[i], t[j] + (2 * np.pi if j == 0 else 0)
            guess = (z[i] + z[j]) / 2
            try:
                rt = brentq(lambda a: native(a, guess)[0], lo, hi, xtol=1e-8)
            except ValueError:
                continue
            _, x, det = native(rt, guess)
            positions.append([x / k, rt, det])
        if positions:
            data = np.array(positions)
            print(
                "isolated roots with positive/negative determinant; min/max abs Cartesian determinant",
                np.count_nonzero(data[:, 2] > 0),
                np.count_nonzero(data[:, 2] < 0),
                min(abs(data[:, 2])),
                max(abs(data[:, 2])),
                flush=True,
            )
    if fit_degree:
        theta = grid(angles, offset + 0.171)
        target = z - jn_zeros(1, 1)[0]
        coeff = np.linalg.lstsq(wall_basis(theta, fit_degree), target, rcond=None)[0]
        result = dict(record)
        result["wall"] = coeff.tolist()
        return result


if __name__ == "__main__":
    c = argparse.ArgumentParser(description=__doc__)
    c.add_argument("input", type=Path)
    c.add_argument("--index", type=int, default=0)
    c.add_argument("--nodes", type=int, nargs="+", default=[176, 224])
    c.add_argument("--angles", type=int, default=857)
    c.add_argument("--roots", action="store_true")
    c.add_argument("--band", type=int, default=13)
    c.add_argument("--fit-degree", type=int, default=0)
    c.add_argument("--output", type=Path)
    a = c.parse_args()
    r = json.loads(a.input.read_text())[a.index]
    for j, n in enumerate(a.nodes):
        fitted = examine(
            r, n, a.band, a.angles + 2 * j, 0.271 + 0.131 * j, a.fit_degree, a.roots
        )
    if a.output and a.fit_degree:
        a.output.write_text(json.dumps([fitted], indent=2) + "\n")
