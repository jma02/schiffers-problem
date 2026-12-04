"""Exploratory MFS scan for the winding of a one-plane-wave soft-wall conormal."""

import argparse
import ctypes
import ctypes.util
import sys

import numpy as np


def hankel_functions():
    windows = sys.platform == "win32"
    library = ctypes.CDLL("msvcrt" if windows else ctypes.util.find_library("m"))

    def function(name):
        raw = getattr(library, "_" + name if windows else name)
        raw.argtypes = [ctypes.c_double]
        raw.restype = ctypes.c_double
        return np.vectorize(raw, otypes=[float])

    return [function(name) for name in ("j0", "y0", "j1", "y1")]


def sample(k, amplitude, lobes, size, angles, functions):
    def wall(t):
        return np.exp(1j * t) * (1 + amplitude * np.cos(lobes * t))

    def kernel(points, sources):
        return k * np.abs(points[:, None] - sources)

    angles_s = 2 * np.pi * np.arange(size) / size
    sources = wall(angles_s + 0.45j / lobes)
    if np.any(np.abs(sources) >= 1 + amplitude * np.cos(lobes * np.angle(sources))):
        raise ValueError("Trial sources must be interior.")
    j0, y0, j1, y1 = functions
    collocation = wall(2 * np.pi * np.arange(2 * size) / (2 * size))
    directions = np.exp(1j * angles)
    t = 2 * np.pi * (np.arange(4 * size) + 0.25) / (4 * size)
    points = wall(t)
    normals = np.exp(1j * t) * (
        1 + amplitude * np.cos(lobes * t) + 1j * amplitude * lobes * np.sin(lobes * t)
    )
    normals /= np.abs(normals)
    dist = kernel(collocation, sources)
    matrix = j0(dist) + 1j * y0(dist)
    rhs = -np.exp(1j * k * (collocation[:, None] * directions.conj()).real)
    coeff = np.linalg.lstsq(matrix, rhs, rcond=1e-13)[0]
    dist = kernel(points, sources)
    ray = (points[:, None] - sources) * k / dist
    projection = (ray * normals.conj()[:, None]).real
    incident = np.exp(1j * k * (points[:, None] * directions.conj()).real)
    deriv = 1j * k * (normals[:, None] * directions.conj()).real * incident
    q = deriv - k * ((j1(dist) + 1j * y1(dist)) * projection) @ coeff
    residual = np.abs(incident + (j0(dist) + 1j * y0(dist)) @ coeff).max(axis=0)
    delta = np.angle(np.roll(q, -1, axis=0) * q.conj())
    winding = np.rint(delta.sum(axis=0) / (2 * np.pi)).astype(int)
    return winding, np.abs(q).min(axis=0), residual, abs(delta).sum(axis=0) / (2 * np.pi)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", default=94, type=int)
    parser.add_argument("--k", default=[4, 6, 8, 10, 12, 14, 16], type=float, nargs="+")
    parser.add_argument("--lobes", default=[3, 4, 5], type=int, nargs="+")
    parser.add_argument("--amplitude", default=0.35, type=float)
    parser.add_argument("--angle", type=float)
    args = parser.parse_args()
    functions = hankel_functions()
    print("k, lobes, incidence, winding, min |q|, max trace residual, variation/(2pi)")
    for lobes in args.lobes:
        angles = np.pi * np.arange(1, 32) / (32 * lobes)
        if args.angle is not None:
            angles = np.array([args.angle])
        for k in args.k:
            w, clearance, res, variation = sample(
                k, args.amplitude, lobes, args.size, angles, functions
            )
            i = max(range(len(angles)), key=lambda j: (abs(w[j]), clearance[j]))
            print(k, lobes, f"{angles[i]:.12f}", w[i], f"{clearance[i]:.4g}",
                  f"{res[i]:.3g}", f"{variation[i]:.4f}", flush=True)


if __name__ == "__main__":
    main()
