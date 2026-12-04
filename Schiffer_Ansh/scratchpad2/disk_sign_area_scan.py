"""Exploratory sampling of the excess areas of several disk sign regions."""

import sys
from math import pi

import numpy as np
from flint import arb, ctx


def connected_volumes(signs, weights):
    """Label connected runs on a half-disk. Keep only runs reaching the rim."""
    parent = []

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    volumes, axis, rim = [], [], []
    previous = []
    for j, row in enumerate(signs):
        edges = np.flatnonzero(np.diff(row, prepend=False, append=False))
        current = []
        ip = 0
        for lo, hi in zip(edges[::2], edges[1::2]):
            index = len(parent)
            parent.append(index)
            volumes.append((hi - lo) * weights[j])
            axis.append(lo == 0 or hi == len(row))
            rim.append(j == len(signs) - 1)
            while ip < len(previous) and previous[ip][1] <= lo:
                ip += 1
            scan = ip
            while scan < len(previous) and previous[scan][0] < hi:
                parent[root(previous[scan][2])] = root(index)
                scan += 1
            current.append((lo, hi, index))
        previous = current
    groups = {}
    for i, vol in enumerate(volumes):
        index = root(i)
        mass, touch, reached = groups.get(index, (0., False, False))
        groups[index] = mass+vol, touch or axis[i], reached or rim[i]
    masses = []
    for vol, touch, reached in groups.values():
        if reached:
            masses.extend([2*vol] if touch else [vol,vol])
    return sorted(masses, reverse=True)


def trial(k, rmin=.36, nr=140, nt=440, phases=48):
    ctx.prec = 72
    dr = (1-rmin)/nr
    radii = rmin + (np.arange(nr) + .5) * dr
    theta = (np.arange(nt) + .5) * pi / nt
    n = np.arange(42)
    harmonics = np.cos(n[:,None]*theta)
    # Use the stable real radial determinant at fixed positive arguments.
    jk = np.array([float(arb(k).bessel_j(int(t))) for t in n])
    yk = np.array([float(arb(k).bessel_y(int(t))) for t in n])
    co = (1 + (n != 0)) * (1j ** (n+1)) / (jk + 1j*yk)
    radial = []
    for r in radii:
        z = arb(k*r)
        j = np.array([float(z.bessel_j(int(t))) for t in n])
        y = np.array([float(z.bessel_y(int(t))) for t in n])
        radial.append(co * (j*yk-y*jk))
    field = np.asarray(radial) @ harmonics
    pressure = co @ harmonics
    weights = dr*radii*pi/nt
    area_min = pi*(2.4048255577/k)**2
    best = (-100.,)
    for j in range(phases):
        phase = np.exp(1j*pi*j/phases)
        projected = (phase*field).real
        signs = (phase*pressure).real > 0
        transitions_half = np.count_nonzero(signs[1:] != signs[:-1])
        cells = sorted(connected_volumes(projected>0,weights)
                       + connected_volumes(projected<0,weights),reverse=True)
        excess = (transitions_half+1)*area_min + sum(max(0.,a-area_min) for a in cells) - pi
        if excess > best[0]:
            best = excess,j,transitions_half,cells[:6]
    return best


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        k = float(arg)
        excess, phase, count, cells = trial(k)
        print(f"k={k:.5f}, phase={phase}π/48, {2*count} marks, excess={excess:.6f}, "
              f"areas={[round(a,4) for a in cells]}",flush=True)
