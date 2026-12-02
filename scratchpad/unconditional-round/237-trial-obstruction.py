"""Verify three independent modes below one inside the 2.23 trial enclosure."""

import sys
from fractions import Fraction as F
from importlib import import_module
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

sys.path.insert(0, str(Path(__file__).resolve().parent))
certificate = import_module("237-native-radius")
DEN = 48
CORNERS = ((0, 0), (1, 0), (0, 1), (1, 1))


def interior_mesh():
    certificate.configure(F(223, 100), False, None)
    roof = certificate.roof
    roof.HEIGHTS, roof.SLOPES, roof.SECOND = certificate.fitted_spline(
        "237-230-trial.json"
    )
    rows = roof.expanded_rows()
    left = ceil(DEN * rows[0][2] / rows[0][0])
    right = floor(DEN * rows[14][2] / rows[14][0])
    cap = {}
    for i in range(left, right + 1):
        x = F(i, DEN)
        top = min(certificate.graph(x)[0], *(h - u * x for u, v, h in rows if v))
        cap[i] = floor(DEN * top)
    cells = {(i, j) for i in range(left, right) for j in range(min(cap[i], cap[i + 1]))}
    vertices = {(i + dx, j + dy) for i, j in cells for dx, dy in CORNERS}
    # Each retained nodal hat has its whole support inside the curved region.
    # Reflection supplies the lower half of a support touching the axis.
    nodes = [
        (i, j)
        for i, j in sorted(vertices)
        if all((i - dx, j - dy) in cells for dx, dy in CORNERS if j >= dy)
    ]
    return sorted(cells), nodes


def check(cells, nodes, odd):
    numbers = {p: k for k, p in enumerate(p for p in nodes if p[1] or not odd)}
    stars = np.array(
        [[numbers.get((i + dx, j + dy), -1) for dx, dy in CORNERS] for i, j in cells]
    )
    ii = np.broadcast_to(stars[:, :, None], (len(cells), 4, 4))
    jj = ii.swapaxes(1, 2)
    valid = (ii >= 0) & (jj >= 0)
    coords = ii[valid], jj[valid]
    shape = len(numbers), len(numbers)
    m = np.array([[2, 1], [1, 2]], dtype=np.int64)
    k = np.array([[1, -1], [-1, 1]], dtype=np.int64)
    k6 = np.kron(k, m) + np.kron(m, k)
    m36 = np.kron(m, m)

    def assemble(cell):
        return coo_matrix(
            (np.broadcast_to(cell, ii.shape)[valid], coords), shape=shape
        ).tocsc()

    stiffness, mass = assemble(k6), assemble(m36)
    count = 1 if odd else 2
    _, vectors = eigsh(
        stiffness.astype(float),
        k=count,
        M=mass.astype(float),
        sigma=0,
        v0=np.ones(len(numbers)),
    )
    trials = np.rint(2**20 * vectors / np.max(np.abs(vectors), axis=0)).astype(np.int64)
    assert np.max(np.abs(trials)) <= 2**20
    # This bounds the sum of absolute products in each integer dot product.
    max_row = 4 * max(np.abs(a).sum(axis=1).max() for a in (k6, m36))
    assert len(numbers) * int(max_row) * 2**40 < 2**63
    gram = []
    for v in trials.T:
        row = []
        for w in trials.T:
            energy = int(v @ (stiffness @ w))
            norm = int(v @ (mass @ w))
            row.append(6 * DEN**2 * energy - norm)
        gram.append(row)
    assert gram[0][0] < 0
    if not odd:
        assert gram[0][1] == gram[1][0] and gram[0][0] * gram[1][1] > gram[0][1] ** 2
    print(
        f"{'Odd' if odd else 'Even'} trial space of dimension {count} has negative energy-minus-mass Gram matrix {gram}."
    )


if __name__ == "__main__":
    cells, nodes = interior_mesh()
    assert len(cells) == 66450
    check(cells, nodes, False)
    check(cells, nodes, True)
