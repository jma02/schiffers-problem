"""Independent floating-point forward check of the one-wave disk-array experiment.

Generate the input with one_wave_demo.py --save data.npz, then run
OPENBLAS_NUM_THREADS=1 python one_wave_direct.py data.npz [--quick].
The forward solves take only the two sampled radius graphs and the fixed disk
centers as input. Stored far fields are used only in the final comparisons.

We collocate exp(ix) plus physical outgoing cylindrical waves on each wall.
The full common-disk matrix is dense (4771 by 4771 complex doubles, 347 MiB).
Quick mode uses 2569 by 2569 (101 MiB). On the reference CPU, single-threaded
full and quick runs took 23 s and 12 s, with peak RSS of 620 MiB and 269 MiB.
"""

import argparse
from pathlib import Path

import numpy as np
from scipy import linalg, special


CENTERS = Path(__file__).with_name("one_wave_centers.csv")
DISK_RADIUS = 2 * np.exp(-np.euler_gamma - np.pi / 0.38)


def angles(count, shift):
    return (2 * np.pi / count) * (np.arange(count) + shift)


def wall_points(samples, theta):
    """Evaluate the real trigonometric interpolant of an equispaced radius graph."""
    frequencies = np.fft.fftfreq(len(samples), 1 / len(samples))
    coefficients = np.fft.fft(samples) / len(samples)
    radius = (np.exp(1j * theta[:, None] * frequencies) @ coefficients).real
    return radius * np.exp(1j * theta)


def central_modes(points, modes, radius):
    order = abs(modes)
    radial = special.hankel1(order, abs(points)[:, None]) / special.hankel1(order, radius)
    return radial * np.exp(1j * np.angle(points)[:, None] * modes)


class DirectArray:
    def __init__(self, order):
        xy = np.loadtxt(CENTERS, delimiter=",", skiprows=1)
        self.centers = xy[:, 0] + 1j * xy[:, 1]
        self.order = order
        self.modes = np.arange(-order, order + 1)
        self.denominator = special.hankel1(np.arange(order + 1), DISK_RADIUS)
        self.points, indices, offsets = self.mesh(len(self.modes), 0.39)
        matrix = self.basis(self.points, indices, offsets)
        self.lu = linalg.lu_factor(matrix, overwrite_a=True)
        self.plane = linalg.lu_solve(self.lu, -np.exp(1j * self.points.real))

    def mesh(self, count, shift):
        # Rotate local meshes with the disk index to vary their physical angles.
        index = np.arange(len(self.centers))
        theta = angles(count, shift)[None, :] + 0.0297 * (index[:, None] % 147)
        offsets = DISK_RADIUS * np.exp(1j * theta).ravel()
        index = np.repeat(index, count)
        return self.centers[index] + offsets, index, offsets

    def basis(self, points, indices=None, offsets=None):
        # Evaluate each source at each physical point. For a point on its own
        # small disk, use its known displacement to avoid cancellation.
        delta = points[:, None] - self.centers
        if indices is not None:
            delta[np.arange(len(points)), indices] = offsets
        radius = abs(delta)
        phase = delta / radius
        stride = len(self.modes)
        result = np.empty((len(points), len(self.centers) * stride), complex, order="F")
        previous = special.hankel1(0, radius)
        result[:, self.order::stride] = previous / self.denominator[0]
        current = special.hankel1(1, radius)
        for m in range(1, self.order + 1):
            amplitude = current / self.denominator[m]
            result[:, self.order + m::stride] = amplitude * phase**m
            result[:, self.order - m::stride] = amplitude * phase.conj()**m
            if m < self.order:
                previous, current = current, (2 * m / radius) * current - previous
        return result

    def far_field(self, central, modes, radius, disks, theta):
        # The mth wave uses H_|m| exp(im theta) for both signs, so the Hankel
        # asymptotic phase here is (-i)^|m|. Include the center translation.
        central_amplitude = central * (-1j)**abs(modes) / special.hankel1(abs(modes), radius)
        field = np.exp(1j * theta[:, None] * modes) @ central_amplitude
        shift = np.exp(-1j * (np.cos(theta)[:, None] * self.centers.real
                              + np.sin(theta)[:, None] * self.centers.imag))
        disk_amplitude = disks.reshape(len(self.centers), -1) / self.denominator[abs(self.modes)]
        phases = np.exp(1j * theta[:, None] * self.modes) * (-1j)**abs(self.modes)
        field += np.sum((shift @ disk_amplitude) * phases, axis=1)
        return np.sqrt(2 / np.pi) * np.exp(-0.25j * np.pi) * field


def solve_wall(array, samples, order, theta, stored_theta, check_disks):
    radius = np.mean(samples)
    modes = np.arange(-order, order + 1)
    response = linalg.lu_solve(array.lu, central_modes(array.points, modes, radius))
    # The disk equations give disk coefficients = plane - response @ central.
    # Substitute into this wall's overdetermined pressure equations.
    x = wall_points(samples, angles(4 * order + 39, 0.291))
    disk_basis = array.basis(x)
    matrix = central_modes(x, modes, radius) - disk_basis @ response
    rhs = -np.exp(1j * x.real) - disk_basis @ array.plane
    central, _, rank, singular = linalg.lstsq(matrix, rhs, lapack_driver="gelsd")
    if rank != len(modes):
        raise ArithmeticError(f"Central trace matrix has rank {rank} of {len(modes)}")
    disks = array.plane - response @ central

    def pressure(points, indices=None, offsets=None):
        field = np.exp(1j * points.real) + central_modes(points, modes, radius) @ central
        return field + array.basis(points, indices, offsets) @ disks

    y = wall_points(samples, angles(654, 0.943))
    diagnostics = {"central condition": singular[0] / singular[-1],
                   "central wall residual": abs(pressure(y)).max()}
    if check_disks:
        points, indices, offsets = array.mesh(19, 0.0625)
        error = 0.0
        for start in range(0, len(points), 110):
            batch = slice(start, start + 110)
            error = max(error, abs(pressure(points[batch], indices[batch], offsets[batch])).max())
        diagnostics["all-disk wall residual"] = error

    def far(t):
        return array.far_field(central, modes, radius, disks, t)

    pattern = far(theta)
    forward = far(np.array([0.0]))[0]
    power = 2 * np.pi * np.mean(abs(pattern)**2)
    # Lossless scattering of exp(ix) at k=1 with outgoing e^(ir)/sqrt(r).
    diagnostics["integrated power"] = power
    diagnostics["optical theorem defect"] = abs(power + np.sqrt(8 * np.pi)
                                               * (np.exp(0.25j * np.pi) * forward).real)
    return pattern, far(stored_theta), diagnostics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="data.npz from one_wave_demo.py --save")
    parser.add_argument("--quick", action="store_true", help="use 7 small-disk modes instead of 13")
    args = parser.parse_args()
    disk_order, central_order = (3, 98) if args.quick else (6, 111)
    array = DirectArray(disk_order)
    theta = angles(4093, 0.723)
    print(f"{len(array.points)} common-disk equations, central modes ±{central_order}, "
          f"{len(theta)} observation directions")
    with np.load(args.archive) as data:
        circles = [np.full(512, r) for r in special.jn_zeros(1, 2)]
        for label, walls, reference in [("fitted", data["walls"], data["far"]),
                                        ("circle", circles, data["control"])]:
            fields = []
            for side, samples, stored in zip(("inner", "outer"), walls, reference, strict=True):
                field, on_grid, diagnostics = solve_wall(array, samples, central_order, theta,
                                                        data["theta"], label == "fitted")
                fields.append(field)
                diagnostics["difference from stored pattern"] = abs(on_grid - stored).max()
                print(f"{label} {side}")
                for name, value in diagnostics.items():
                    print(f"  {name:30} {value:.9g}")
            print(f"{label} maximum complex far-field difference {abs(fields[0] - fields[1]).max():.9g}")


if __name__ == "__main__":
    main()
