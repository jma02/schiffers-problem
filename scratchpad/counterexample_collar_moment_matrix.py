"""Compare ideal exterior collar controls with passive sites in the physical thirteen-body field.

The tested moments pair the linearized interior trace with the complex conormal
of the tuned dipole and real Fourier tests. All singular-value results are numerical.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy import linalg, special

from counterexample_combined_layer_check import (
    Boundary,
    candidate_geometry,
    grid,
    matrix_block,
    outgoing,
)

HERE = Path(__file__).parent


def basis(theta, degree):
    arg = theta[:, None] * np.arange(1, degree + 1)
    return np.column_stack([np.cos(arg), np.sin(arg)])


def single(x, y, k):
    return 0.25j * outgoing(0, k * abs(x[:, None] - y))


def single_self(curve, k):
    z = curve.points
    n = len(z)
    r = abs(z[:, None] - z)
    np.fill_diagonal(r, 1.0)
    diff = (np.arange(n)[:, None] - np.arange(n)) % n
    modes = abs(np.fft.fftfreq(n, 1 / n))
    coeff = np.zeros(n)
    coeff[1:] = -1 / modes[1:]
    weights = 2 * np.pi * np.fft.ifft(coeff).real
    logarg = (2 * np.sin(np.pi * np.arange(n) / n)) ** 2
    logarg[0] = 1.0
    singular = -special.j0(k * r) / (4 * np.pi)
    np.fill_diagonal(singular, -1 / (4 * np.pi))
    smooth = 0.25j * outgoing(0, k * r) - singular * np.log(logarg[diff])
    np.fill_diagonal(
        smooth, 0.25j - (np.euler_gamma + np.log(k * curve.speed / 2)) / (2 * np.pi)
    )
    return smooth * curve.weight + singular * weights[diff] * curve.speed


def dipole_slope(theta, z, k, native_coeff):
    trial = json.loads(
        (HERE / "counterexample_peripheral_dipole_trial.json").read_text()
    )
    j = special.jn_zeros(1, 1)[0]
    modes = np.array([row[0] for row in trial])
    coef = np.array([complex(row[1], row[2]) for row in trial])
    scaling = np.array(
        [(j / 2) ** abs(int(m)) / math.factorial(abs(int(m))) for m in modes]
    )
    raw = (
        np.exp(1j * theta[:, None] * modes)
        * special.jvp(abs(modes), k * abs(z)[:, None])
    ) @ (coef * (j / 2) / scaling)
    curve = Boundary(z)
    normal_radial = (np.exp(1j * theta) * curve.normal.conjugate()).real
    return (
        k * (native_coeff[0] * raw + native_coeff[1] * raw.conjugate()) / normal_radial
    )


def experiment(
    owner_n, nt, ns, offsets, bands, solve_band=None, save=None, record_file=None
):
    record = json.loads(
        (
            Path(record_file)
            if record_file
            else HERE / "counterexample_peripheral_exact_doublet_candidate.json"
        ).read_text()
    )[0]
    curves, insert, k, alpha = candidate_geometry(record, owner_n, 0.275)
    owners = np.concatenate([curve.points for curve in curves])
    ma = np.block(
        [[matrix_block(c.points, d, k, c is d) for d in curves] for c in curves]
    )
    lu = linalg.lu_factor(ma, check_finite=False)

    def response(load):
        return linalg.lu_solve(lu, -load, check_finite=False)

    def evaluation(x):
        return np.column_stack([matrix_block(x, curve, k) for curve in curves])

    def incident(x):
        return np.exp(1j * k * (x * np.exp(-1j * alpha)).real)

    mu = response(incident(owners))
    t = grid(nt, 0.135)
    inner = Boundary(insert(t))
    ev = evaluation(inner.points)
    guard = 1.84 / k * np.exp(1j * t)
    u_guard = incident(guard) + evaluation(guard) @ mu
    dip = np.array(
        [np.mean(u_guard * np.exp(-1j * m * t)) / special.j1(1.84) for m in (1, -1)]
    )
    if record_file:
        step = 1e-5 / k
        xp, xm = inner.points + step * inner.normal, inner.points - step * inner.normal
        q = ((incident(xp) - incident(xm)) + (evaluation(xp) - evaluation(xm)) @ mu) / (
            2 * step
        )
    else:
        q = dipole_slope(t, inner.points, k, dip)
    tests = basis(t, max(bands))
    # Zero mean of the admissible current is handled by omitting the constant
    # test. The constant source direction is checked explicitly as a null control.
    right = q[:, None] * np.column_stack([np.ones(len(t)), tests])
    induced = response(
        single(owners, inner.points, k) @ (inner.weight[:, None] * right)
    )
    trace = single_self(inner, k) @ right + ev @ induced
    test_op = tests.T * (inner.weight * q.conjugate())
    ideal = (test_op @ trace).imag
    psi = grid(ns, 0.573)
    skin = Boundary(insert(psi))
    site_tests = np.column_stack([np.ones(ns), basis(psi, max(bands))])

    def band_blocks(matrix, b):
        cols = np.r_[np.arange(b), max(bands) + np.arange(b)]
        return matrix[np.ix_(cols, 1 + cols)], matrix[cols, 0]

    for b in bands:
        ref, constant = band_blocks(ideal, b)
        sv = linalg.svdvals(ref)
        print(
            "reference",
            b,
            "singular max and min; symmetric min; constant leakage",
            sv[0],
            sv[-1],
            linalg.eigvalsh((ref + ref.T) / 2)[0],
            np.linalg.norm(constant),
            flush=True,
        )

    for eps in offsets:
        sites = skin.points + eps * skin.normal
        value = incident(sites) + evaluation(sites) @ mu
        green = single(inner.points, sites, k) + ev @ response(single(owners, sites, k))
        actual = (
            test_op @ (green @ ((skin.weight * value / eps)[:, None] * site_tests))
        ).imag
        for b in bands:
            block, const = band_blocks(actual, b)
            ref, _ = band_blocks(ideal, b)
            sv = linalg.svdvals(block)
            # An unrestricted Fourier density 1+sum h_j test_j is positive
            # whenever ||h||_1<1. This also nulls the projected response.
            h = linalg.solve(block, -const, check_finite=False)
            low_basis = basis(psi, b)
            ones = 1 + low_basis @ h
            print(
                "physical",
                eps,
                b,
                "min singular / relative perturbation / null-profile minimum / max",
                sv[-1],
                linalg.norm(block - ref, 2) / linalg.svdvals(ref)[-1],
                min(ones),
                max(ones),
                flush=True,
            )

        if solve_band is not None:
            b = solve_band
            cols = np.r_[np.arange(b), max(bands) + np.arange(b)]
            basis_s = basis(psi, b)
            measure = test_op[cols]
            block, const = band_blocks(actual, b)
            null = 1 + basis_s @ linalg.solve(block, -const)
            target_native = incident(inner.points) + ev @ mu
            f0 = (measure @ target_native).imag
            direct = linalg.solve(block, f0)
            if min(null) <= 0:
                print("positive profile unavailable at this offset", eps, flush=True)
                continue
            mean = 2 * max(np.max(-(basis_s @ direct) / null), 1e-8)
            profile = mean * null + basis_s @ direct
            beta0 = skin.weight / eps
            beta = beta0 * profile
            deriv = beta0[:, None] * basis_s
            points = sites[:, None] - sites
            np.fill_diagonal(points, 1.0)
            free = 0.25j * outgoing(0, k * abs(points))
            np.fill_diagonal(free, 0.0)
            response_sites = response(single(owners, sites, k))
            cs = free + evaluation(sites) @ response_sites + 0.25j * np.eye(ns)
            response_test = measure @ green

            def evaluate(betas, dc=False):
                mat = np.eye(ns) + betas[:, None] * cs
                factor = linalg.lu_factor(mat)
                weights = linalg.lu_solve(factor, -betas * value)
                err = f0 + (response_test @ weights).imag
                if dc:
                    field = value + cs @ weights
                    dw = linalg.lu_solve(factor, -field[:, None] * deriv)
                    return err, weights, (response_test @ dw).imag
                return err, weights

            for iteration in range(12):
                err, weights, jac = evaluate(beta, True)
                if max(abs(err)) < 2e-14:
                    break
                update = deriv @ linalg.solve(jac, -err)
                negative = update < 0
                length = min(
                    1, 0.90 * min(-beta[negative] / update[negative], default=np.inf)
                )
                while length > 1e-6 and np.linalg.norm(
                    evaluate(beta + length * update)[0]
                ) >= np.linalg.norm(err):
                    length *= 0.5
                if length <= 1e-6:
                    break
                beta += length * update
            err, weights = evaluate(beta)
            refined = target_native + green @ weights
            guard = (
                incident(1.84 / k * np.exp(1j * t))
                + evaluation(1.84 / k * np.exp(1j * t))
                @ (mu + response_sites @ weights)
                + single(1.84 / k * np.exp(1j * t), sites, k) @ weights
            )
            sv = linalg.svdvals(np.stack([guard.real, guard.imag]))

            # At the new minimum, first-order radial motion removes the parallel
            # component. Evaluate the moved physical curve from on/off-wall
            # Green fields when the changes are small compared with clearance.
            def corrected(z):
                return (
                    incident(z)
                    + evaluation(z) @ (mu + response_sites @ weights)
                    + single(z, sites, k) @ weights
                )

            r = abs(inner.points)
            direction = np.exp(1j * t)
            for _ in range(4):
                z = r * direction
                field = corrected(z)
                dr = 1e-5 / k
                grad = (
                    corrected(z + dr * direction) - corrected(z - dr * direction)
                ) / (2 * dr)
                move = (field * grad.conjugate()).real / abs(grad) ** 2
                move = np.clip(move, -eps * 0.08, eps * 0.08)
                if max(abs(move)) < 1e-14:
                    break
                r -= move
            radial = corrected(r * direction)
            stats = dict(
                epsilon=eps,
                band=b,
                steps=iteration,
                uncorrected_moment=float(max(abs(f0))),
                remaining_moment=float(max(abs(err))),
                weak_norm=float(np.linalg.norm(err)),
                beta_min=float(min(beta)),
                beta_max=float(max(beta)),
                largest_log10_radius=float(
                    (np.log(2 / k) - np.euler_gamma - 2 * np.pi / max(beta))
                    / np.log(10)
                ),
                native_rms=float(np.sqrt(np.mean(abs(refined) ** 2))),
                native_max=float(max(abs(refined))),
                radial_rms=float(np.sqrt(np.mean(abs(radial) ** 2))),
                radial_max=float(max(abs(radial))),
                radial_motion=float(max(abs(r - abs(inner.points)))),
                guard_rms=float(np.sqrt(np.mean(abs(guard) ** 2))),
                guard_rank=float(sv[-1] / sv[0]),
            )
            print("joint passive solve", stats, flush=True)
            if save:
                Path(save).write_text(
                    json.dumps(
                        dict(
                            eps=eps,
                            band=b,
                            angular_offset=0.573,
                            beta=beta.tolist(),
                            summary=stats,
                        ),
                        indent=2,
                    )
                    + "\n"
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--owner-n", type=int, default=72)
    p.add_argument("--targets", type=int, default=512)
    p.add_argument("--sites", type=int, default=256)
    p.add_argument("--eps", nargs="+", type=float, default=[0.002, 0.006, 0.02, 0.05])
    p.add_argument("--bands", nargs="+", type=int, default=[3, 7, 11, 13])
    p.add_argument("--solve-band", type=int)
    p.add_argument("--save")
    p.add_argument(
        "--record",
        help="Use this physical geometry and its own native conormal for the moment tests",
    )
    a = p.parse_args()
    experiment(
        a.owner_n, a.targets, a.sites, a.eps, a.bands, a.solve_band, a.save, a.record
    )
