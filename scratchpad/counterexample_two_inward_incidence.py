"""Minimize the far-field difference over incidence for a fixed two-face geometry."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import optimize, special
from counterexample_combined_layer_check import grid
from counterexample_expanding_sectors import norm
from counterexample_two_inward_faces import make_trial, ANGLE


def trial_space(tr):
    data = json.loads(
        Path(__file__)
        .with_name("counterexample_exponential_center_trials.json")
        .read_text()
    )
    theta = np.angle(tr.guard) - ANGLE
    basis = 0j
    for sign, key in [(1, "plus"), (-1, "minus")]:
        co = np.array([complex(*v) for v in data[key]])
        m = np.arange(len(co))
        factor = np.exp(m * np.log(data["k"] / 2) - special.gammaln(m + 1))
        basis += np.exp(1j * sign * theta[:, None] * m) @ (
            co * special.jv(m, 1.84) / factor
        )
    q, _ = np.linalg.qr(np.column_stack([basis.real, basis.imag]))
    return q


def search(record, n):
    tr = make_trial(n, 0.387)
    p = record["parameters"]
    nodes = 384
    outputs = tr.solve(p, grid(nodes), fields=True)
    indices = np.rint(np.fft.fftfreq(nodes, 1 / nodes)).astype(int)
    series = [np.fft.fft(values, axis=1) / nodes for values in outputs]
    edge = max(
        abs(series[0][:, abs(indices) >= 164]).max(),
        abs(series[1][:, abs(indices) >= 164]).max(),
    )
    print("magnitude of high angular coefficients", edge, flush=True)

    def norm_energies(s):
        # The sampled energies are trigonometric polynomials of up to double the order.
        cutoff = 4096
        c = np.zeros((len(s), cutoff), complex)
        c[:, indices % cutoff] = s
        return np.mean(abs(np.fft.ifft(c, axis=1) * cutoff) ** 2, axis=0)

    ratio = norm_energies(series[0]) / norm_energies(series[1])
    T = grid(len(ratio))
    q = trial_space(tr)
    waves = np.zeros((len(tr.guard), len(T)), complex)
    waves[:, indices % len(T)] = series[-1]
    waves = np.fft.ifft(waves, axis=1) * len(T)
    energy = np.mean(abs(waves) ** 2, axis=0)
    trace_sq = abs(np.mean(waves**2, axis=0))
    rank = np.sqrt(np.maximum(0, (energy - trace_sq) / (energy + trace_sq)))
    eligible = (np.sqrt(energy) > 0.5) & (rank > 0.14)
    error = norm(waves - q @ (q.conj().T @ waves)) / np.sqrt(energy)
    j_far = np.argmin(np.where(eligible, ratio, np.inf))
    j_match = np.argmin(np.where(eligible, error, np.inf))
    for label, j in [("strong far minimum", j_far), ("strong interior match", j_match)]:
        print(
            label,
            T[j],
            np.sqrt(ratio[j]),
            "inner fit relative RMS",
            error[j],
            "interior RMS, rank",
            np.sqrt(energy[j]),
            rank[j],
            flush=True,
        )
    candidate = np.flatnonzero(
        (ratio <= np.roll(ratio, -1)) & (ratio < np.roll(ratio, 1))
    )

    def evaluate(a):
        direction = np.exp(1j * a * indices)
        new, old, wall, bulk = (s @ direction for s in series)
        energy = np.mean(abs(bulk) ** 2)
        p = abs(np.mean(bulk * bulk))
        return np.array(
            [
                norm(new) / norm(old),
                norm(wall),
                np.sqrt(energy),
                np.sqrt(max(0, (energy - p) / (energy + p))),
            ]
        )

    ranked = []
    for i in candidate[np.argsort(ratio[candidate])[:15]]:
        da = 2 * np.pi / len(ratio)
        a = optimize.minimize_scalar(
            lambda t: evaluate(t)[0],
            bounds=(T[i] - da, T[i] + da),
            method="bounded",
            options={"xatol": 1e-11},
        ).x
        ranked.append((float(a % (2 * np.pi)), *evaluate(a).tolist()))
    print("best unrestricted incidence and metrics", ranked[:3], flush=True)
    strong = [v for v in ranked if v[3] > 0.5 and v[4] > 0.14]
    if strong:
        print(
            "best with interior RMS > .5, quadrature ratio > .14", strong[0], flush=True
        )
    return list(dict.fromkeys([ranked[0][0], T[j_far], T[j_match]]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--record",
        type=Path,
        default=Path(__file__).with_name("counterexample_two_inward_faces.json"),
    )
    p.add_argument("--search-nodes", type=int, default=1050)
    p.add_argument("--verify", type=int, nargs="*", default=[])
    args = p.parse_args()
    rec = json.loads(args.record.read_text())
    chosen = search(rec, args.search_nodes)
    for i, n in enumerate(args.verify):
        tr = make_trial(n, 0.297 + i * 0.18)
        induced, old, trace, bulk = tr.solve(
            rec["parameters"], np.array(chosen), fields=True
        )
        q = trial_space(tr)
        for j, alpha in enumerate(chosen):
            err = norm(bulk[:, j] - q @ (q.conj().T @ bulk[:, j])) / norm(bulk[:, j])
            print(
                "fresh forward solve",
                alpha,
                "relative far",
                norm(induced[:, j]) / norm(old[:, j]),
                "relative inner fit",
                err,
                "interior",
                norm(bulk[:, j]),
                "wall",
                norm(trace[:, j]),
                flush=True,
            )
