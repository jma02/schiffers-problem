"""Test increasing orders of fixed-eigenspace Taylor matching in thirteen owners.

All shape coordinates are the stored pre-tanh Fourier coefficients. The four
real auxiliary load constraints keep both original dipoles fixed. Their zeros
recover the one-wave sound-soft problem. The central wall is held fixed.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import null_space, svdvals
from scipy.special import hankel1, jv

import counterexample_peripheral_shapes as p
from counterexample_peripheral_dipole_tune import PeripheralDoublet
from counterexample_resonant_shape_control import Bordered


def real_rows(v):
    return np.concatenate((v.real, v.imag), axis=0)


class FixedJets:
    def __init__(self, record, order, nodes, ratio):
        self.wall = np.asarray(record["wall"])
        self.model = Bordered(
            record["degree"], nodes, 56, source_ratio=ratio, owner_offset=0.371
        )
        self.x = np.r_[np.asarray(record["outer"]).ravel(), self.wall]
        basis = PeripheralDoublet(self.wall, order)
        self.m = basis.m
        _, _, self.interior = basis.fold(np.zeros(3))
        self.dip = basis.dip
        m = self.m
        source = self.model.sources
        self.scale = basis.scales * np.where(m < 0, (-1.0) ** abs(m), 1.0)
        self.inc = self.scale * (1j**m) * np.exp(-1j * m * p.ALPHA)
        self.trans = (
            self.scale[:, None]
            * (
                hankel1(m, p.K * abs(source)[:, None])
                * np.exp(-1j * np.angle(source)[:, None] * m)
            ).T
        )

    def evaluate(self, x):
        model = self.model
        model.evaluate(x)
        c = self.inc + self.trans @ model.weights
        dc = self.trans @ model.weight_derivatives
        self.defect = c - self.interior @ c[self.dip]
        self.derivative = dc - self.interior @ dc[self.dip]

    def system(self, n):
        mask = (abs(self.m) <= n) & (abs(self.m) != 1)
        rows = np.vstack(
            (
                self.model.load_jac[:, : self.model.outer],
                real_rows(self.derivative[mask]),
            )
        )
        rhs = np.r_[real_rows(self.model.loads), real_rows(self.defect[mask])]
        return rhs, rows

    def stats(self, n):
        previous = max(1, n - 1)
        _, olda = self.system(previous)
        prevnull = null_space(olda / np.linalg.norm(olda, axis=1)[:, None], rcond=1e-12)
        pair = abs(self.m) == n
        newa = real_rows(self.derivative[pair])
        rn = np.linalg.norm(newa, axis=1)
        value, grad = self.system(n)
        gn = np.linalg.norm(grad, axis=1)
        normalized = grad / gn[:, None]
        sv = svdvals(normalized)
        step = np.linalg.lstsq(normalized, -value / gn, rcond=1e-12)[0]
        ns = svdvals((newa / rn[:, None]) @ prevnull)
        return [
            n,
            np.linalg.norm(self.defect[pair]),
            ns[-1],
            sv[-1],
            sv[0] / sv[-1],
            np.max(abs(step)),
            np.linalg.norm(step),
        ]

    def newton(self, x, degree, maxiter):
        self.evaluate(x)
        res, jac = self.system(degree)
        weights = np.linalg.norm(jac, axis=1)
        for it in range(maxiter):
            self.evaluate(x)
            res, jac = self.system(degree)
            old = np.linalg.norm(res / weights)
            if old < 1e-12:
                break
            step = np.linalg.lstsq(jac / weights[:, None], -res / weights, rcond=1e-12)[
                0
            ]
            scale = min(1, 0.015 / max(1e-100, np.max(abs(step))))
            for _ in range(14):
                trial = x.copy()
                trial[: self.model.outer] += scale * step
                self.evaluate(trial)
                newval = self.system(degree)[0]
                if np.linalg.norm(newval / weights) < old:
                    x = trial
                    break
                scale *= 0.5
            else:
                break
        self.evaluate(x)
        res = self.system(degree)[0]
        return x, dict(
            degree=degree,
            step_max=max(abs(x - self.x)),
            load=max(abs(self.model.loads)),
            jet=np.linalg.norm(res[4:]),
            next=np.linalg.norm(self.defect[abs(self.m) == degree + 1]),
            wall_rms=self.model.metrics()[0],
        )


def independent_check(record, nodes, degree):
    from counterexample_combined_layer_check import Boundary, Scattering

    t = p.grid(nodes, 0.538)
    center = np.exp(2j * np.pi * np.arange(13) / 13)
    coeff = np.asarray(record["outer"])
    fourier = p.polar_basis(t, record["degree"])
    limit = record["limit"]
    radius = (
        0.8 * np.sin(np.pi / 13) * (1 + limit * np.tanh((coeff @ fourier.T) / limit))
    )
    boundaries = [Boundary(c + r * np.exp(1j * t)) for c, r in zip(center, radius)]
    native = Scattering(boundaries, p.K, p.ALPHA)
    basis = PeripheralDoublet(record["wall"], 40)
    _, _, eig = basis.fold(np.zeros(3))
    t = p.grid(227, 0.351)
    m = basis.m
    select = (abs(m) <= degree) & (abs(m) != 1)
    dft = np.exp(-1j * m[:, None] * t) / len(t)
    errors = []
    for s in [4.26, 4.83]:
        c = (
            basis.scales
            * (dft @ native.total(s / p.K * np.exp(1j * t)))
            / jv(abs(m), s)
        )
        defect = c - eig @ c[basis.dip]
        errors.append(
            [
                np.linalg.norm(defect[select]),
                np.linalg.norm(defect[abs(m) == degree + 1]),
            ]
        )
    t = p.grid(1007, 0.217)
    wall = (
        (p.FIRST_DIPOLE + p.wall_basis(t, 18) @ record["wall"]) / p.K * np.exp(1j * t)
    )
    u = native.total(wall)
    guard = native.total(1.84 / p.K * np.exp(1j * t))
    print(
        "independent native CFIE, nodes, degree, [joint jet error, first omitted] on two circles, wall RMS, max, bulk RMS, ratio",
        nodes,
        degree,
        errors,
        np.mean(abs(u) ** 2) ** 0.5,
        max(abs(u)),
        p.guard_values(guard),
        flush=True,
    )
    return defect[select]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", nargs="+", type=int, default=[49, 69])
    parser.add_argument("--newton", nargs="*", type=int, default=[])
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--output")
    parser.add_argument("--verify")
    parser.add_argument(
        "--polish",
        action="store_true",
        help="one combined-field defect correction with fixed dipoles",
    )
    parser.add_argument("--degree", type=int, default=9)
    args = parser.parse_args()
    filename = Path(__file__).with_name(
        "counterexample_peripheral_exact_doublet_candidate.json"
    )
    record = json.loads((Path(args.verify) if args.verify else filename).read_text())[0]
    p.configure(record["family"])
    p.LIMIT = record["limit"]
    for n in args.nodes:
        if args.verify:
            defect = independent_check(record, n, args.degree)
            if args.polish:
                if not args.output:
                    parser.error("--polish requires --output")
                model = FixedJets(record, 40, 69, 0.73)
                model.evaluate(model.x)
                _, jac = model.system(args.degree)
                scale = np.linalg.norm(jac, axis=1)
                rhs = np.r_[np.zeros(4), real_rows(defect)]
                step = np.linalg.lstsq(jac / scale[:, None], -rhs / scale, rcond=1e-12)[
                    0
                ]
                record = dict(
                    record,
                    outer=(model.x[: model.model.outer] + step)
                    .reshape(p.COUNT, -1)
                    .tolist(),
                )
                Path(args.output).write_text(json.dumps([record], indent=2) + "\n")
            continue
        model = FixedJets(record, 28, n, 0.66 if n < 60 else 0.73)
        model.evaluate(model.x)
        print(
            "nodes",
            n,
            "guard RMS, ratio",
            model.model.metrics()[2:],
            "wall RMS, max",
            model.model.metrics()[:2],
            flush=True,
        )
        print(
            "order, coefficient norm, min singular on previous nullspace, min singular cumulative, cumulative condition, peak Newton coefficient, Newton coefficient norm",
            flush=True,
        )
        for d in [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18]:
            print(" ".join(f"{v:.6g}" for v in model.stats(d)), flush=True)
        x = model.x.copy()
        for d in args.newton:
            x, stats = model.newton(x, d, args.steps)
            print("Newton", stats, flush=True)
            if args.output:
                row = dict(
                    record, outer=x[: model.model.outer].reshape(p.COUNT, -1).tolist()
                )
                Path(args.output).write_text(json.dumps([row], indent=2) + "\n")


if __name__ == "__main__":
    main()
