"""Floating radial screen for the selected two-inward-face geometry."""

import json
from pathlib import Path

import numpy as np
from matplotlib.path import Path as Polygon
from scipy.spatial import cKDTree

from counterexample_two_inward_faces import ANGLE, BASE, dense, displaced


def main():
    record = Path(__file__).with_name("counterexample_two_inward_faces.json")
    parameters = json.loads(record.read_text())["parameters"]
    # Decimal central-wall fit recorded in nonvanishing-curvature-resonant-insert.md.
    a, b = 0.0000299917852364, 0.0000284479982047
    c, d = -0.00296698910936, 0.00296683361899
    coefficients = {
        1: (c - 1j*d)/2, 2: -1.5*(a - 1j*b),
        3: -0.04, 4: -0.0525*np.exp(0.25j*np.pi),
    }
    coefficients.update({-m: v.conjugate() for m, v in coefficients.items()})

    def exponent(t):
        return sum(v * t**m for m, v in coefficients.items())

    theta = 2*np.pi*np.arange(1024)/1024
    spec = np.fft.fft(np.exp(exponent(np.exp(1j*theta)))) / 1024
    directions = np.exp(2j*np.pi*(np.arange(8192) + 0.5)/8192)
    directions = directions[(coefficients[4]*directions**4).real > 0]
    z = sum(spec[m % 1024] * directions**(m+1)/(m+1)
            for m in range(-42, 43) if abs(m) != 1)
    w = z.conj()
    turn = np.exp(1j*ANGLE)*3.817045139356612/json.loads(BASE.read_text())["k"]

    hosts = []
    for boundary in dense(3072):
        points = displaced(boundary, parameters)
        xy = np.column_stack([points.real, points.imag])
        max_edge = max(abs(np.roll(points, -1) - points))
        hosts.append((Polygon(np.vstack([xy, xy[:1]])), cKDTree(xy), max_edge/2))

    def enters_material(y):
        xy = np.column_stack([y.real, y.imag])
        in_window = (abs(y) > 1.20) & (abs(y) < 21.1)
        hits = np.zeros(len(y), dtype=bool)
        for polygon, tree, half_edge in hosts:
            idx = np.flatnonzero(in_window & ~hits)
            inside = idx[polygon.contains_points(xy[idx])]
            if inside.size:
                # Vertex distance minus half the maximal edge bounds polygon-edge
                # distance from below. This margin concerns the sampled polygon.
                distance = tree.query(xy[inside])[0]
                hits[inside[distance > 0.015 + half_edge]] = True
        return hits

    print("Sampled strict growth directions:", len(directions))
    step = 0.002
    for i in range(3000):
        mid = 1 + (i + 0.5)*step
        density = np.exp(exponent(directions*mid))
        z += step*directions*density
        w -= step*density/(directions*mid**2)
        keep = ~(enters_material(turn*z) | enters_material(turn*w.conj()))
        directions, z, w = directions[keep], z[keep], w[keep]
        if (i + 1) % 100 == 0 or not directions.size:
            print(f"r={1+(i+1)*step:.3f}: {len(directions)} surviving rays")
        if not directions.size:
            break


if __name__ == "__main__":
    main()
