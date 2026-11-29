"""Adjust just the mean and both second harmonics of the stored peripheral candidate."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import jv
from counterexample_all_radius_wall_search import grid, wall_basis
from counterexample_ring_doublet import FIRST_DIPOLE as J11
from counterexample_tuned_dipole_array import small_bessel_scales


class PeripheralDoublet:
    def __init__(self, wall, order):
        self.m = m = np.arange(-order, order + 1)
        self.wall = np.asarray(wall)
        self.degree = (len(wall) - 1) // 2
        self.idx = np.array([0, 2, self.degree + 2])
        self.theta = grid(6 * len(m), 0.0)
        self.angular = np.exp(1j * self.theta[:, None] * m)
        self.form = wall_basis(self.theta, self.degree)
        self.scales = small_bessel_scales(m)
        self.dip = np.flatnonzero(abs(m) == 1)
        self.other = np.flatnonzero(abs(m) != 1)

    def fold(self, x):
        rad = J11 + self.form @ self.wall + self.form[:, self.idx] @ x
        basis = jv(abs(self.m), rad[:, None]) * self.angular / self.scales
        mat = np.fft.fft(basis, axis=0)[self.m] / len(rad)
        eig = np.zeros((len(self.m), 2), complex)
        eig[self.dip] = np.eye(2)
        eig[self.other] = np.linalg.solve(
            mat[np.ix_(self.other, self.other)], -mat[np.ix_(self.other, self.dip)]
        )
        rem = mat[self.dip] @ eig
        return np.array([rem[0, 0].real, rem[1, 0].real, rem[1, 0].imag]), rem, eig

    def solve(self):
        x = np.zeros(3)
        for _ in range(3):
            v, _, _ = self.fold(x)
            if max(abs(v)) < 1e-16:
                break
            d = 2e-7
            J = np.column_stack(
                [
                    (self.fold(x + ej * d)[0] - self.fold(x - ej * d)[0]) / (2 * d)
                    for ej in np.eye(3)
                ]
            )
            x -= np.linalg.solve(J, v)
        _, rem, eig = self.fold(x)
        t = grid(2011, 0.378)
        wb = wall_basis(t, self.degree)
        rad = J11 + wb @ self.wall + wb[:, self.idx] @ x
        b = (
            np.exp(1j * t[:, None] * self.m)
            * jv(abs(self.m), rad[:, None])
            / self.scales
        )
        dif = np.max(abs(b @ eig))
        return x, dif, float(np.max(abs(rem))), eig


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--input",
        default=str(
            Path(__file__).with_name("counterexample_peripheral_shape_candidates.json")
        ),
    )
    p.add_argument("--index", type=int, default=1)
    p.add_argument("--output")
    args = p.parse_args()
    data = json.loads(Path(args.input).read_text())
    record = data[args.index]
    for order in (18, 25, 34, 44, 55):
        model = PeripheralDoublet(record["wall"], order)
        correction, peak, rem, eig = model.solve()
        print(order, [float(c) for c in correction], peak, rem, flush=True)
    updated = model.wall.copy()
    updated[model.idx] += correction
    tuned = dict(
        record,
        wall=updated.tolist(),
        dipole_tuning=dict(
            indices=model.idx.tolist(),
            kr_correction=correction.tolist(),
            basis_residual=peak,
            order=order,
        ),
    )
    if args.output:
        Path(args.output).write_text(json.dumps([tuned], indent=2) + "\n")


if __name__ == "__main__":
    main()
