"""One plane wave, 367 fixed round disks, and two alternative central walls.

Run with Python 3.11, NumPy and SciPy. Use --quick for a low-order check.
The full run computes independent forward solutions and pointwise checks of
the physical traces, including the small disks. It uses floating point.
The coordinates in one_wave_centers.csv are part of the input experiment.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg as la
from scipy import special as sp
from scipy.signal import resample


ROOT = Path(__file__).resolve().parent
DISK_RADIUS = 2 * np.exp(-np.euler_gamma - np.pi / 0.38)
REFERENCE = sp.jn_zeros(1, 2)
H = sp.hankel1
J = sp.jv


def angles(n, shift=0.0):
    return (np.arange(n) + shift) * (2 * np.pi / n)


def centers():
    coordinates = np.loadtxt(ROOT / "one_wave_centers.csv", delimiter=",", skiprows=1)
    return coordinates[:, 0] + 1j * coordinates[:, 1]


def wave(z, m):
    """Signed-order outgoing mode in complex position coordinates."""
    return H(m, abs(z)) * np.exp(1j * m * np.angle(z))


class Array:
    """Outgoing multipoles of the fixed circular scatterers, including returns."""

    def __init__(self, order):
        self.z = centers()
        self.order = order
        self.indices = np.arange(-order, order + 1)
        delta = self.z[:, None] - self.z[None, :]
        np.fill_diagonal(delta, np.inf)
        self.separation = abs(delta).min()
        if self.separation <= 2 * DISK_RADIUS:
            raise ValueError("Overlapping array disks")
        np.fill_diagonal(delta, 1)
        # Graf translation from order m at one disk to order l at another.
        # The coefficient is H_{m-l}(|delta|) exp(i (m-l) arg(delta)).
        self.G = {}
        for j in range(-2 * order, 2 * order + 1):
            self.G[j] = wave(delta, j)
            np.fill_diagonal(self.G[j], 0)
        self.tau = {m: -J(m, DISK_RADIUS) / H(m, DISK_RADIUS) for m in self.indices}
        self.factor = la.lu_factor(np.eye(len(self.z)) / self.tau[0] - self.G[0])

    def scatter(self, incident):
        """Solve order zero by LU at each iteration of the nonzero orders."""
        c = {m: np.zeros_like(incident[m]) for m in self.indices}
        for step in range(30):
            rhs = incident[0].copy()
            for m in self.indices:
                if m != 0:
                    rhs += self.G[m] @ c[m]
            c[0] = la.lu_solve(self.factor, rhs)
            updated = {0: c[0]}
            change = 0.0
            for l in self.indices:
                if l == 0:
                    continue
                rhs = incident[l].copy()
                for m in self.indices:
                    rhs += self.G[m - l] @ c[m]
                updated[l] = self.tau[l] * rhs
                # Monitor the change in pressure units at the actual disk.
                change = max(change, abs(updated[l] - c[l]).max() * abs(H(l, DISK_RADIUS)))
            if step >= 2 and change < 2e-14:
                self.iterations = step + 1
                return c
            c = updated
        raise ArithmeticError(f"Array iteration stopped at trace change {change:.3g}")


class Experiment:
    """Linear responses to the plane and to every central outgoing mode."""

    def __init__(self, disk_order=6, central_order=105, regular_order=124, h=3.5):
        self.array = array = Array(disk_order)
        self.h = h
        self.modes = k = np.arange(-central_order, central_order + 1)
        self.orders = n = np.arange(-regular_order, regular_order + 1)
        self.den = H(k, h)
        z = array.z[:, None]
        # Column zero is the actual plane P=exp(ix). All other columns are
        # responses to H_k(r) exp(ik theta)/H_k(h) from the central site.
        incident = {
            l: np.column_stack(
                (1j**l * np.exp(1j * z.real), wave(z, k - l) / self.den)
            )
            for l in array.indices
        }
        self.disk = array.scatter(incident)
        self.regular = sum(
            wave(-array.z[None, :], m - n[:, None]) @ self.disk[m]
            for m in array.indices
        )
        self.regular[:, 0] += 1j**n

    def trace_matrix(self, radius, theta, derivative=False):
        """Pressure at the central site using the regular translation series."""
        r = radius[:, None]
        n, k = self.orders, self.modes
        inc, out = J(n, r), H(k, r)
        if derivative:
            inc = inc * n / r - J(n + 1, r)
            out = out * k / r - H(k + 1, r)
        result = (inc * np.exp(1j * n * theta[:, None])) @ self.regular
        result[:, 1:] += out * np.exp(1j * k * theta[:, None]) / self.den
        return result

    def far_matrix(self, theta):
        """Full complex coefficient of exp(ir)/sqrt(r) at each sensor."""
        shift = np.exp(-1j * np.real(np.exp(-1j * theta[:, None]) * self.array.z))
        phi = theta[:, None] - np.pi / 2
        result = sum(np.exp(1j * m * phi) * (shift @ c) for m, c in self.disk.items())
        result[:, 1:] += np.exp(1j * self.modes * phi) / self.den
        return np.sqrt(2 / np.pi) * np.exp(-0.25j * np.pi) * result

    def direct_pressure(self, x, c, self_offsets=None, batch=160):
        """Evaluate physical waves directly without a central regular expansion.

        For points on disk j we supply the exact offset from center j. This
        avoids loss of precision when two coordinates of size 40 are subtracted
        to obtain a displacement of size 0.00029.
        """
        amplitudes = {m: mat @ c for m, mat in self.disk.items()}
        answer = np.empty(len(x), complex)
        for start in range(0, len(x), batch):
            sl = slice(start, start + batch)
            z = x[sl, None]
            field = np.exp(1j * z[:, 0].real)
            field += (wave(z, self.modes) / self.den) @ c[1:]
            delta = z - self.array.z
            if self_offsets is not None:
                idx, offset = self_offsets
                delta[np.arange(len(z)), idx[sl]] = offset[sl]
            distance = abs(delta)
            unit = delta / distance
            prev, curr = H(0, distance), H(1, distance)
            field += prev @ amplitudes[0]
            for m in range(1, self.array.order + 1):
                phase = unit**m
                field += (curr * phase) @ amplitudes[m]
                field += (-1) ** m * ((curr * phase.conj()) @ amplitudes[-m])
                prev, curr = curr, (2 * m / distance) * curr - prev
            answer[sl] = field
        return answer

    def disk_residual(self, c, n=19):
        z = self.array.z
        idx = np.repeat(np.arange(len(z)), n)
        offset = np.tile(DISK_RADIUS * np.exp(1j * angles(n, 0.27)), len(z))
        field = self.direct_pressure(z[idx] + offset, c, (idx, offset))
        return abs(field).max()

    def forward(self, radii, fit_count=544):
        """Fit just one given wall, with no constraints from the other wall."""
        r = resample(radii, fit_count)
        mat = self.trace_matrix(r, angles(fit_count))
        # Rescale the columns to the given wall before solving least squares.
        scale = self.den / H(self.modes, r.mean())
        coeffs, _, rank, _ = la.lstsq(mat[:, 1:] * scale, -mat[:, 0], lapack_driver="gelsy")
        if rank != len(scale):
            raise ArithmeticError("Rank loss in the separate forward problem")
        return np.r_[1.0, scale * coeffs]

    def physical_walls(self, c, theta):
        """Locate the physical graphs by their real quadrature on actual rays."""
        result = []
        for base in REFERENCE:
            r = np.full(len(theta), base)
            for _ in range(15):
                value = np.exp(-1j * theta) * (self.trace_matrix(r, theta) @ c)
                slope = np.exp(-1j * theta) * (self.trace_matrix(r, theta, True) @ c)
                step = value.real / slope.real
                r -= step
                if abs(step).max() < 2e-13:
                    break
            else:
                raise ArithmeticError("Physical graph did not converge")
            result.append(r)
        return np.array(result)


def columns(r, z, orders, fn, denominator=1, sharp=False):
    """Analytic polar modes on the graph and their radial derivatives.

    At fixed z, differentiating r^(-m) H_m(r) uses -H_(m+1).
    For the conjugated series use r^m H_m^(2) and H_(m-1)^(2).
    The remaining derivative of 1/zeta=z/r^2 is included below.
    """
    t = r / z if sharp else z / r
    shift = -1 if sharp else 1
    scale = t[:, None] ** orders / denominator
    scale *= (z / r**2 if sharp else 1 / z)[:, None]
    return (
        fn(orders, r[:, None]) * scale,
        -shift * fn(orders + shift, r[:, None]) * scale,
    )


def analytic_pair(r, z, model, c, sharp):
    regular = model.regular.conj() if sharp else model.regular
    den = model.den.conj() if sharp else model.den
    hankel = sp.hankel2 if sharp else H
    v = c.conj() if sharp else c
    inc, inc_r = columns(r, z, model.orders, J, sharp=sharp)
    out, out_r = columns(r, z, model.modes, hankel, den, sharp)
    matrix = inc @ regular
    matrix[:, 1:] += out
    derivative = inc_r @ (regular @ v) + out_r @ v[1:]
    if sharp:
        derivative -= 2 * (matrix @ v) / r
    return matrix, derivative


def projected_equations(model, c, z, graphs, directions, order):
    """Solve P=0 on the auxiliary circle, then project Q and its derivative."""
    residual, rows = [], []
    for j, r in enumerate(graphs):
        for _ in range(18):
            A, Ar = analytic_pair(r, z, model, c, False)
            B, Br = analytic_pair(r, z, model, c, True)
            step = (A @ c + B @ c.conj()) / (Ar + Br)
            if abs(step).max() < 5e-13:
                break
            r -= step
        else:
            raise ArithmeticError("Complex graph failed to converge")
        Q = (A @ c - B @ c.conj()) / (2j)
        # Differentiate on the graph using dr=-(dA+dB)/(Ar+Br).
        D = ((A[:, 1:] @ directions) * Br[:, None]
             - (B[:, 1:] @ directions.conj()) * Ar[:, None]) / (1j * (Ar + Br)[:, None])
        f = np.fft.fft(Q) / len(z)
        jac = np.fft.fft(D, axis=0) / len(z)
        if j == 0:
            residual.append(f[:1].real)
            rows.append(jac[:1].real)
        residual.extend([f[-order:].real, f[-order:].imag])
        rows.extend([jac[-order:].real, jac[-order:].imag])
    return np.concatenate(residual), np.vstack(rows)


def solve_pair(model, order, samples=None):
    """Real Newton iteration for the paired negative Laurent projections."""
    n = samples or max(128, 4 * order + 8)
    z = model.h * np.exp(1j * angles(n))
    graphs = [np.full(n, r, complex) for r in REFERENCE]
    active = np.arange(1 - order, 2 + order) + len(model.modes) // 2
    count = len(active)
    directions = np.zeros((len(model.modes), 2 * count - 1), complex)
    directions[active, np.arange(count)] = 1.0
    # C_1/H_1(h) is real. A phase rotation imposes that constraint.
    central = active[order]
    directions[central, order] = model.den[central] / abs(model.den[central])
    directions[np.delete(active, order), count + np.arange(count - 1)] = 1j
    x = np.zeros(2 * count - 1)
    for step in range(12):
        c = np.r_[1.0, directions @ x]
        residual, jac = projected_equations(model, c, z, graphs, directions, order)
        dx = la.solve(jac, -residual)
        if abs(dx).max() < 5e-12 and abs(residual).max() < 2e-13:
            return c, step, np.linalg.cond(jac)
        x += dx
    raise ArithmeticError("The paired Newton iteration did not converge")


def check(model, order, far, nval=1024):
    c, steps, condition = solve_pair(model, order)
    theta = angles(nval)
    walls = model.physical_walls(c, theta)
    probe = angles(2 * nval)[1::2]
    between = resample(walls, 2 * nval, axis=1)[:, 1::2]
    # New angles test the physical boundary independently of the graph solve.
    base = [model.trace_matrix(r, probe) for r in between]
    common_err = [abs(M @ c).max() for M in base]
    separate = [model.forward(r) for r in walls]
    separate_err = [abs(M @ f).max() for M, f in zip(base, separate)]
    f1, f2 = (far @ x for x in separate)
    stats = dict(
        order=order,
        newton_updates=steps,
        jacobian_condition=condition,
        max_radial_changes=abs(walls - REFERENCE[:, None]).max(axis=1).tolist(),
        common_wall_errors=common_err,
        forward_wall_errors=separate_err,
        far_difference=abs(f1 - f2).max(),
        far_max=abs(f1).max(),
    )
    return stats, c, walls, separate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--save", type=Path, help="Save numerical data for the plots")
    args = parser.parse_args()
    if args.quick:
        model = Experiment(disk_order=2, central_order=52, regular_order=66)
        orders = [16, 32]
    else:
        model = Experiment()
        orders = [16, 32, 48, 64, 80, 96]
    n = 1440
    far = model.far_matrix(angles(n, 0.153))
    print(f"{len(model.array.z)} disks, radius {DISK_RADIUS:.12g}, "
          f"minimum separation {model.array.separation:.9g}")
    print(f"Disk order {model.array.order}, iterations {model.array.iterations}")
    circle_fields = [far @ model.forward(np.full(512, r)) for r in REFERENCE]
    control = abs(circle_fields[0] - circle_fields[1]).max()
    print(f"Unmoved-circle control, maximum far-field difference {control:.9g}")
    results = []
    for order in orders:
        stats, c, walls, separate = check(model, order, far)
        results.append(stats)
        print(json.dumps(stats), flush=True)
    if not args.quick:
        theta = angles(2 * walls.shape[1])[1::2]
        rr = resample(walls, 2 * walls.shape[1], axis=1)[:, 1::2]
        physical = [
            abs(model.direct_pressure(r * np.exp(1j * theta), c)).max() for r in rr
        ]
        print(f"Direct wall errors {physical}, all array disks {model.disk_residual(c):.6g}")
        change = [abs(far @ (f - c)).max() for f in separate]
        print(f"Separate forward solutions vs common field {change}")
    if args.save:
        np.savez(
            args.save,
            walls=walls,
            orders=orders,
            common=np.array([r["common_wall_errors"] for r in results]),
            difference=np.array([r["far_difference"] for r in results]),
            theta=angles(n, 0.153),
            far=np.array([far @ x for x in separate]),
            control=np.array(circle_fields),
            coeff=c,
            regular=model.regular @ c,
            modes=model.modes,
            h=model.h,
        )


if __name__ == "__main__":
    main()
