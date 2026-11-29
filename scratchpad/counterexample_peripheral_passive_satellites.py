"""Positive, passive sound-soft monopoles outside the thirteen-owner insertion."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize, special
from counterexample_combined_layer_check import (
    candidate_geometry,
    grid,
    matrix_block,
    outgoing,
)
from counterexample_peripheral_dipole_tune import PeripheralDoublet

HERE = Path(__file__).parent
SEED = HERE / "counterexample_peripheral_exact_doublet_candidate.json"


def real_data(v):
    return np.concatenate((v.real, v.imag), axis=0)


def free(x, z, k, diag=False):
    distance = abs(x[:, None] - z)
    if diag:
        np.fill_diagonal(distance, 1.0)
    result = 0.25j * outgoing(0, k * distance)
    if diag:
        np.fill_diagonal(result, 0.25j)
    return result


def angular_derivative(v):
    m = np.fft.fftfreq(len(v), 1 / len(v))
    scale = 1j * m if v.ndim == 1 else 1j * m[:, None]
    deriv = np.fft.ifft(scale * np.fft.fft(v, axis=0), axis=0)
    return deriv.real if np.isrealobj(v) else deriv


def flux(r, v, u, q, dr, dv, du, dc):
    # Outgoing normal current integrated against physical arclength, in kr coordinates.
    rp = angular_derivative(r)
    vp = angular_derivative(v)
    ratio = rp / r
    turn = (vp / v).imag
    a = r + rp * ratio
    c = (v.conj() * u).imag
    w = a * c + ratio * turn * q * q
    if dr is None:
        return w
    dp = angular_derivative(dr)
    dwratio = (dp - ratio[:, None] * dr) / r[:, None]
    da = dr + ratio[:, None] * dp + rp[:, None] * dwratio
    dturn = ((angular_derivative(dv) - (vp / v)[:, None] * dv) / v[:, None]).imag
    dq = ((v.conj() / abs(v))[:, None] * du).imag
    return w, c[:, None] * da + a[:, None] * dc + (turn * q * q)[:, None] * dwratio + (
        ratio * q * q
    )[:, None] * dturn + (2 * ratio * turn * q)[:, None] * dq


class Background:
    """Simultaneous CFIE solve for the specified incident plane and every point source."""

    def __init__(self, record, sites, n, offset, extra=(), first_data=None):
        self.curves, self.insert, self.k, self.alpha = candidate_geometry(
            record, n, offset
        )
        self.curves += list(extra)
        self.sites = sites
        mat = np.block(
            [
                [matrix_block(x.points, y, self.k, x is y) for y in self.curves]
                for x in self.curves
            ]
        )
        points = np.concatenate([b.points for b in self.curves])
        self.n = n
        self.homogeneous = first_data is not None
        fields = np.column_stack(
            (
                self.incident(points) if first_data is None else first_data,
                free(points, sites, self.k),
            )
        )
        self.density = linalg.solve(mat, -fields, check_finite=False)
        self.u, self.H = self.field(sites, diagonal=True)

    def incident(self, z):
        return (
            np.zeros(len(z), complex)
            if self.homogeneous
            else np.exp(1j * self.k * np.real(z * np.exp(-1j * self.alpha)))
        )

    def field(self, z, diagonal=False):
        layer = np.concatenate(
            [matrix_block(z, b, self.k) for b in self.curves], axis=1
        )
        v = layer @ self.density
        return self.incident(z) + v[:, 0], free(z, self.sites, self.k, diagonal) + v[
            :, 1:
        ]


class Target:
    def __init__(self, bg, record, angles, offset, degree=18):
        self.bg = bg
        self.t = t = grid(angles, offset)
        self.u, self.G = bg.field(bg.insert(t))
        self.guard, self.guard_G = bg.field(
            1.84 / bg.k * np.exp(1j * grid(121, offset + 0.37))
        )
        basis = PeripheralDoublet(record["wall"], 28)
        m = basis.m
        s = 3.61
        theta = grid(157, offset + 0.19)
        field, green = bg.field(s / bg.k * np.exp(1j * theta))
        dft = np.exp(-1j * m[:, None] * theta) / len(theta)
        f = (basis.scales / special.jv(abs(m), s))[:, None] * dft
        _, _, eig = basis.fold(np.zeros(3))
        op = f - eig @ f[basis.dip]
        self.jet = op @ field
        self.jet_G = op @ green
        self.m = m
        self.sub = (abs(m) <= degree) & (abs(m) != 1)
        self.last = None

    def physical(self, beta):
        if self.last is not None and np.array_equal(self.last, beta):
            return
        self.last = beta.copy()
        bg = self.bg
        idx = np.flatnonzero(beta > 0)
        w = np.zeros(len(beta), complex)
        if len(idx):
            M = np.eye(len(idx)) + beta[idx, None] * bg.H[np.ix_(idx, idx)]
            fac = linalg.lu_factor(M)
            w[idx] = linalg.lu_solve(fac, -beta[idx] * bg.u[idx])
        self.w = w
        self.ubar = bg.u + bg.H @ w
        self.native = self.u + self.G @ w
        self.bulk = self.guard + self.guard_G @ w
        self.c = self.jet + self.jet_G @ w
        self.amp = np.linalg.norm(self.bulk) / np.sqrt(len(self.bulk))
        sv = linalg.svdvals(np.array([self.bulk.real, self.bulk.imag]))
        self.ratio = sv[-1] / sv[0]
        self.Dw = -np.diag(self.ubar)
        if len(idx):
            # Resolvent identity on active rows also differentiates inactive strengths.
            self.Dw[idx] += linalg.lu_solve(
                fac, beta[idx, None] * bg.H[idx] * self.ubar[None, :]
            )

    def relaxed(self, beta, mode):
        self.physical(beta)
        if not hasattr(self, "mid"):
            self.mid = self.bg.insert(self.t)
            self.unit = np.exp(1j * self.t) / self.bg.k
            clear = np.min(abs(self.mid[:, None] - self.bg.sites)) * self.bg.k
            h = min(0.0006, max(2e-6, clear * 0.025))
            plus, gplus = self.bg.field(self.mid + h * self.unit)
            minus, gminus = self.bg.field(self.mid - h * self.unit)
            self.d1 = (plus - minus) / (2 * h)
            self.d2 = (plus + minus - 2 * self.u) / h**2
            self.g1 = (gplus - gminus) / (2 * h)
            self.g2 = (gplus + gminus - 2 * self.G) / h**2
            self.trust = min(0.035, clear * 0.25)
        a = self.native
        b = self.d1 + self.g1 @ self.w
        c = self.d2 + self.g2 @ self.w
        x = np.zeros(len(a))
        for _ in range(6):
            f = a + x * (b + 0.5 * x * c)
            v = b + x * c
            val = np.real(v.conj() * f) / (abs(v) ** 2 + np.real(c.conj() * f))
            x = np.clip(x - val, -self.trust, self.trust)
            if max(abs(val)) < 1e-13:
                break
        f = a + x * (b + 0.5 * x * c)
        v = b + x * c
        g = self.G + x[:, None] * (self.g1 + 0.5 * x[:, None] * self.g2)
        self.relaxed_kr = x
        self.relaxed_value = f
        self.signed = (v.conj() * f).imag / abs(v)
        if mode[0] == "s":
            vdata = self.signed
            dg = (v.conj() / abs(v))[:, None] * g
            J = (dg @ self.Dw).imag
        else:
            vdata = (v.conj() * f).imag
            du = g @ self.Dw
            dv = (self.g1 + x[:, None] * self.g2) @ self.Dw
            ds = (
                -(v.conj()[:, None] * du + f[:, None] * dv.conj()).real
                / (abs(v) ** 2 + (f.conj() * c).real)[:, None]
            )
            J = (v.conj()[:, None] * du + f[:, None] * dv.conj()).imag + (
                c.conj() * f
            ).imag[:, None] * ds
        if mode[0] == "f":
            vdata, J = flux(
                abs(self.mid) * self.bg.k + x,
                v,
                f,
                self.signed,
                ds,
                dv + c[:, None] * ds,
                du,
                J,
            )
        suffix = mode[1:]
        if not suffix:
            return vdata / len(vdata) ** 0.5, J / len(vdata) ** 0.5
        parts = suffix.split("-")
        degrees = (
            [int(parts[0])]
            if len(parts) == 1
            else range(int(parts[0]), int(parts[1]) + 1)
        )
        basis = []
        for d in degrees:
            if d == 0:
                basis.append(np.ones(len(self.t)))
            else:
                basis.extend(
                    [np.sqrt(2) * np.cos(d * self.t), np.sqrt(2) * np.sin(d * self.t)]
                )
        test = np.array(basis) / len(self.t)
        return test @ vdata, test @ J

    def exact_relaxed(self, beta):
        self.physical(beta)
        rad = self.bg.insert(self.t)
        direction = np.exp(1j * self.t) / self.bg.k
        weights = self.bg.density @ np.r_[1, self.w]
        active = np.flatnonzero(beta > 0)

        def amplitude(z):
            layer = np.concatenate(
                [matrix_block(z, curve, self.bg.k) for curve in self.bg.curves], axis=1
            )
            return (
                self.bg.incident(z)
                + layer @ weights
                + free(z, self.bg.sites[active], self.bg.k) @ self.w[active]
            )

        delta = np.zeros(len(rad))
        h = 2e-6
        for _ in range(6):
            loc = rad + delta * direction
            u = amplitude(loc)
            d = (amplitude(loc + h * direction) - amplitude(loc - h * direction)) / (
                2 * h
            )
            shift = np.real(d.conj() * u) / abs(d) ** 2
            delta -= np.clip(shift, -0.02, 0.02)
            if max(abs(shift)) < 1e-11:
                break
        u = amplitude(rad + delta * direction)
        signed = (d.conj() * u).imag / abs(d)
        return dict(
            rms=float(np.linalg.norm(signed) / len(signed) ** 0.5),
            peak=float(max(abs(u))),
            dr=float(max(abs(delta)) / self.bg.k),
            m13=float(2 * abs(np.mean(np.exp(-13j * self.t) * signed))),
            low13=float(np.linalg.norm(np.fft.rfft(signed)[:14] / len(signed))),
        )

    def system(self, beta, mode):
        self.physical(beta)
        if mode.startswith(("s", "c", "f")):
            return self.relaxed(beta, mode)
        if mode == "wall":
            v, A = self.native, self.G
        elif mode == "jet":
            v, A = self.c[self.sub], self.jet_G[self.sub]
        else:
            use = np.isin(abs(self.m), [int(k) for k in mode.split(",")])
            v, A = self.c[use], self.jet_G[use]
        return real_data(v) / np.sqrt(len(v)), real_data(A @ self.Dw) / np.sqrt(len(v))

    def metrics(self, beta):
        self.physical(beta)
        active = np.flatnonzero(beta > 0)
        vals = {
            f"ord{d}": float(np.linalg.norm(self.c[abs(self.m) == d]))
            for d in (0, 2, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20, 22)
        }
        return dict(
            rms=float(np.linalg.norm(self.native) / np.sqrt(len(self.native))),
            peak=float(max(abs(self.native))),
            bulk=float(self.amp),
            ratio=float(self.ratio),
            active=len(active),
            bmax=float(max(beta)),
            **vals,
        )


def nnls(A, b):
    scale = np.linalg.norm(A, axis=0)
    scale = np.maximum(1e-100, scale)
    q = max(1e-25, np.linalg.norm(b))
    try:
        x = optimize.nnls(A / scale, b / q, maxiter=100 * len(scale))[0] * (q / scale)
    except RuntimeError:
        x = optimize.lsq_linear(
            A / scale,
            b / q,
            bounds=(0, np.inf),
            method="bvls",
            tol=1e-12,
            max_iter=2000,
        ).x * (q / scale)
    return x


def efficient(J, v, limit, side=None):
    scale = 1 / np.maximum(1e-13, np.linalg.norm(J, axis=1))
    # Minimize the sum of the actual positive coupling strengths over exact fits.
    q = max(1e-13, max(abs(v * scale)))
    ub = {}
    if side is not None:
        a, b = side
        z = np.linalg.norm(a, axis=1)
        ub = dict(A_ub=a / z[:, None], b_ub=b / (q * z))
    res = optimize.linprog(
        np.ones(J.shape[1]),
        A_eq=J * scale[:, None],
        b_eq=v * scale / q,
        bounds=(0, limit / q),
        method="highs",
        **ub,
    )
    if res.success:
        return res.x * q
    return None


def solve(T, mode, steps, guard, bcap=0.4, limit=0.3, guardstep=False):
    beta = np.zeros(len(T.bg.sites))
    initial, J = T.system(beta, mode)
    delta = nnls(J, -initial)
    dual = initial + J @ delta
    dn = np.linalg.norm(dual)
    cn = np.maximum(1e-100, np.linalg.norm(J, axis=0))
    T.witness = dict(
        mode=mode,
        dual=(dual / max(dn, 1e-30)).tolist(),
        target_product=float(
            initial @ dual / max(dn * np.linalg.norm(initial), 1e-100)
        ),
        min_column_product=float(min(J.T @ dual / cn) / max(dn, 1e-30)),
        max_column_product=float(max(J.T @ dual / cn) / max(dn, 1e-30)),
    )
    print(
        "cone",
        mode,
        "fraction left",
        np.linalg.norm(J @ delta + initial) / np.linalg.norm(initial),
        "active",
        sum(delta > 0),
        "peak beta",
        max(delta),
        flush=True,
    )
    unit = max(np.linalg.norm(initial), 1e-20)
    for it in range(steps):
        v, J = T.system(beta, mode)
        value = np.linalg.norm(v)
        if value < 4e-15:
            break
        # Solve for the new nonnegative beta, linearizing at the current strengths.
        side = None
        if guardstep:
            b = T.bulk
            db = T.guard_G @ T.Dw
            e = np.mean(abs(b) ** 2)
            sq = np.mean(b * b)
            split = abs(sq)
            de = 2 * np.real(np.mean(b.conj()[:, None] * db, axis=0))
            ds = 2 * np.real((sq.conj() / split) * np.mean(b[:, None] * db, axis=0))
            da = de / (2 * T.amp)
            dr = ((de - ds) - T.ratio**2 * (de + ds)) / (2 * T.ratio * (e + split))
            a = np.array([-da, -dr, da, dr])
            side = (
                a,
                np.array(
                    [
                        T.amp - 3.001,
                        T.ratio - 0.37,
                        max(3.5 - T.amp, 0.1),
                        max(0.75 - T.ratio, 0.02),
                    ]
                )
                + a @ beta,
            )
        proposal = efficient(J, J @ beta - v, limit, side) if len(v) < 120 else None
        if proposal is None:
            proposal = delta if not it else nnls(J, J @ beta - v)
            if side is not None and len(v) >= 120:
                ia, ib = side
                mask = ia @ proposal > ib
                if np.any(mask):
                    # Match the guard on its active face while minimizing the trace.
                    # Treating it after a step can stall at the phase-ratio bound.
                    weight = 120 * unit
                    A = np.vstack((J, weight * ia[mask]))
                    b = np.r_[J @ beta - v, weight * ib[mask]]
                    proposal = nnls(A, b)
        proposal = np.clip(proposal, 0, limit)
        shift = proposal - beta
        scale = min(1, bcap / max(1e-90, max(abs(shift))))
        for trial in range(35):
            candidate = beta + scale * shift
            k = T.system(candidate, mode)[0]
            r = np.linalg.norm(k)
            if r < value * (1 - 1e-9) and (
                not guard or (T.amp >= 3 and T.ratio >= 0.35)
            ):
                beta = candidate
                break
            scale *= 0.5
        else:
            break
        if it in (0, 1, 3, 7, 15):
            print(
                "step",
                it + 1,
                "relative fit",
                r / unit,
                "guard",
                T.amp,
                T.ratio,
                flush=True,
            )
        if np.linalg.norm(scale * shift) < 1e-15:
            break
    print("final", mode, T.metrics(beta), flush=True)
    return beta


def sites_for(args, record):
    sites = [
        r * np.exp(1j * grid(args.count, off))
        for r, off in zip(args.radii, (np.arange(len(args.radii)) * 0.371 + 0.131))
    ]
    curves, insert, k, alpha = candidate_geometry(record, 32, 0.4)
    for j, d in enumerate(args.collars):
        t = grid(args.count, 0.137 + j * 0.373)
        z = insert(t)
        dz = (insert(t + 1e-5) - insert(t - 1e-5)) / (2e-5)
        normal = -1j * dz / abs(dz)
        sites.append(z + d * normal)
    return np.concatenate(sites)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record")
    ap.add_argument("--nodes", type=int, default=64)
    ap.add_argument("--count", type=int, default=72)
    ap.add_argument("--radii", nargs="*", type=float, default=[0.345, 0.39, 0.46])
    ap.add_argument("--collars", nargs="*", type=float, default=[])
    ap.add_argument("--guard-step", action="store_true")
    ap.add_argument("--modes", nargs="+", default=["wall", "12,14", "jet"])
    ap.add_argument("--steps", type=int, default=18)
    ap.add_argument("--angles", type=int, default=241)
    ap.add_argument("--output")
    ap.add_argument("--verify")
    ap.add_argument(
        "--allow-any-guard",
        "--dark",
        dest="allow_any_guard",
        action="store_true",
        help="report the bulk RMS and phase ratio without imposing a minimum",
    )
    ap.add_argument("--limit", type=float, default=0.3)
    args = ap.parse_args()
    data = json.loads(Path(args.verify).read_text()) if args.verify else {}
    owner = (
        Path(args.record)
        if args.record
        else SEED.with_name(data.get("owner", SEED.name))
    )
    record = json.loads(owner.read_text())[0]
    if args.verify:
        sites = np.array(data["positions"]) @ np.array([1, 1j])
        rows = data["results"]
    else:
        sites = sites_for(args, record)
    bg = Background(record, sites, args.nodes, 0.239 if not args.verify else 0.752)
    T = Target(bg, record, args.angles, 0.157 if not args.verify else 0.943)
    print(
        "reciprocity",
        np.max(abs(bg.H - bg.H.T)),
        "seed",
        T.metrics(np.zeros(len(sites))),
        flush=True,
    )
    if args.verify:
        for row in rows:
            beta = np.array(row["beta"])
            print(
                row["mode"],
                T.metrics(beta),
                "exact relaxed",
                T.exact_relaxed(beta),
                flush=True,
            )
        return
    out = []
    for mode in args.modes:
        beta = solve(
            T,
            mode,
            args.steps,
            not args.allow_any_guard,
            limit=args.limit,
            guardstep=args.guard_step,
        )
        out.append(dict(mode=mode, beta=beta.tolist(), witness=T.witness))
        print(
            "dual",
            T.witness["min_column_product"],
            T.witness["max_column_product"],
            "nactive",
            sum(beta > 0),
            flush=True,
        )
        if args.output:
            Path(args.output).write_text(
                json.dumps(
                    dict(
                        owner=owner.name,
                        positions=np.column_stack((sites.real, sites.imag)).tolist(),
                        results=out,
                    ),
                    indent=2,
                )
                + "\n"
            )


if __name__ == "__main__":
    main()
