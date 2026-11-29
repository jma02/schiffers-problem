"""Project a passive satellite tangent cone along a few signed remote deformations."""

import argparse
import json
import numpy as np
from scipy import linalg
import counterexample_peripheral_shapes as p
from counterexample_resonant_shape_control import Bordered
from counterexample_peripheral_passive_satellites import (
    Background,
    Target,
    SEED,
    sites_for,
    nnls,
)


def state(model, x, t, z, wavenumber):
    model.evaluate(x)
    w, dw = model.weights, model.weight_derivatives
    g, dg = p.kernels(z, model.sources, np.exp(1j * t))
    incident = p.incident(z)
    v = 1j * wavenumber * np.cos(t - p.ALPHA) * incident + dg @ w
    return v / abs(v), g @ dw


def run(args):
    record = json.loads(SEED.read_text())[0]
    p.configure("thirteen")
    p.LIMIT = record["limit"]
    sites = sites_for(args, record)
    bg = Background(record, sites, args.nodes, 0.347)
    T = Target(bg, record, args.angles, 0.235)
    M = Bordered(record["degree"], 53, 52, source_ratio=0.69)
    x = np.r_[np.array(record["outer"]).ravel(), record["wall"]]
    M.evaluate(x)
    t = T.t
    z = bg.insert(t)
    beta = np.zeros(len(sites))
    r, Js = T.system(beta, args.mode)
    if args.mode.startswith("s"):
        z = z + T.relaxed_kr * np.exp(1j * t) / bg.k
    phase, j = state(M, x, t, z, bg.k)
    signed = (phase.conj()[:, None] * j).imag
    jac = M.load_jac[:, : M.outer]
    null = linalg.null_space(jac / np.linalg.norm(jac, axis=1)[:, None])
    norm = np.sqrt(2)
    low = np.stack(
        [np.ones(len(t))]
        + [f(k * t) * norm for k in range(1, 7) for f in [np.cos, np.sin]]
    ) / len(t)
    # Pick remote directions by their response in degrees <=6 without using the high target.
    _, _, vh = linalg.svd(low @ signed @ null, full_matrices=False)
    dirs = null @ vh[: args.remote].T
    if args.mode == "wall":
        Jo = np.concatenate((j.real, j.imag)) / len(t) ** 0.5
    elif args.mode == "s":
        Jo = signed / len(t) ** 0.5
    else:
        a, b = map(int, args.mode[1:].split("-"))
        test = []
        for k in range(a, b + 1):
            if k == 0:
                test.append(np.ones(len(t)))
            else:
                test.extend([norm * np.cos(k * t), norm * np.sin(k * t)])
        Jo = np.array(test) @ signed / len(t)
    Jo = Jo @ dirs
    Q = linalg.orth(Jo)
    v = r - Q @ (Q.T @ r)
    A = Js - Q @ (Q.T @ Js)
    bet = nnls(A, -v)
    alpha = linalg.lstsq(Jo, -r - Js @ bet)[0]
    correction = dirs @ alpha
    res = r + Js @ bet + Jo @ alpha
    print(
        "base",
        np.linalg.norm(r),
        "after remote only",
        np.linalg.norm(v) / np.linalg.norm(r),
        "passive only",
        np.linalg.norm(r + Js @ nnls(Js, -r)) / np.linalg.norm(r),
        "mixed",
        np.linalg.norm(res) / np.linalg.norm(r),
        "remote rank",
        len(alpha),
        "remote actual max",
        max(abs(correction)),
        "beta max",
        max(bet),
        "active",
        sum(bet > 0),
        "dual minimum normalized column",
        min(A.T @ res / (np.linalg.norm(A, axis=0) * max(np.linalg.norm(res), 1e-100))),
        flush=True,
    )
    for size in [0.25, 0.5, 1.0]:
        if max(abs(correction)) * size > 0.25 or max(bet) * size > 0.5:
            continue
        updated = dict(
            record,
            outer=(x[: M.outer] + size * correction).reshape(p.COUNT, -1).tolist(),
        )
        chosen = bet > 0
        b2 = Background(updated, sites[chosen], 88, 0.649)
        T2 = Target(b2, updated, args.angles, 0.235)
        y = size * bet[chosen]
        rr = T2.system(y, args.mode)[0]
        print(
            "actual fraction",
            size,
            np.linalg.norm(rr) / np.linalg.norm(r),
            T2.metrics(y)["bulk"],
            T2.metrics(y)["ratio"],
            flush=True,
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--count", type=int, default=72)
    ap.add_argument("--radii", nargs="*", type=float, default=[0.345, 0.39, 0.46])
    ap.add_argument("--collars", nargs="*", type=float, default=[])
    ap.add_argument("--nodes", type=int, default=64)
    ap.add_argument("--angles", type=int, default=253)
    ap.add_argument("--mode", default="s1-13")
    ap.add_argument("--remote", type=int, default=8)
    run(ap.parse_args())
