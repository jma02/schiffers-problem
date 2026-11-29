"""Connectivity of the exponential-curvature wall's two physical parameter projections."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import ndimage, integrate
from counterexample_implicit_oval_passages import sheet_apertures, sheet_layout
from counterexample_product_gap_control import INNER, CAP, inner_cut
from counterexample_two_inward_faces import ANGLE, BASE, CENTERS, smooth
from counterexample_exponential_curvature_insert import (
    curvature_coefficients,
    profile_from_spectrum,
)
from counterexample_combined_layer_check import grid

REC = Path(__file__).with_name("counterexample_two_inward_faces.json")
K, A, B, C, D = (
    3.817045139356644,
    2.9991785238589156e-5,
    2.8447998204604e-5,
    -0.002966989109356616,
    0.00296683361899202,
)
SCALE = K / 3.8317059702665555
Q = {
    1: (C - 1j * D) / 2,
    2: -1.5 * (A - 1j * B),
    3: -0.04,
    4: -0.0525 * np.exp(1j * np.pi / 4),
}
Q.update({-m: v.conjugate() for m, v in list(Q.items())})


def loads(path):
    rec = json.loads(Path(path).read_text())
    p = rec["parameters"]
    native = json.loads(BASE.read_text())
    x = np.array(native["x"])
    for idx, v in zip((0, 1, 7, 13, 14), p[4:]):
        x[idx] += v
    return np.asarray(p), x


def fields(r, th):
    e = np.exp(1j * th)
    z0 = profile_from_spectrum(th, curvature_coefficients(0.01, A, B, C, D))
    t = r[:, None] * e
    q = sum(v * t**m for m, v in Q.items())
    rho = np.exp(q)
    z = z0 + e * integrate.cumulative_simpson(rho, x=r, axis=0, initial=0)
    w = z0.conjugate() - e.conjugate() * integrate.cumulative_simpson(
        rho / r[:, None] ** 2, x=r, axis=0, initial=0
    )
    rot = SCALE * np.exp(1j * ANGLE)
    return rot * z, rot * w.conjugate()


def material(z, p, x):
    r = abs(z)
    t = np.angle(z)
    out = np.zeros(r.shape, bool)
    j = (r > 1.20) & (r < 21)
    th = t[j]
    R = r[j]

    def invert(low, high, target, fn):
        for _ in range(28):
            mid = (low + high) / 2
            take = fn(mid) <= target
            low = np.where(take, mid, low)
            high = np.where(take, high, mid)
        return (low + high) / 2

    shift = sum(
        h
        * (
            1
            - smooth((abs(np.angle(np.exp(1j * (th - center)))) - 0.016) / (w - 0.016))
        )
        for h, w, center in zip(p[:2], p[2:4], CENTERS)
    )
    old = R.copy()
    fixed = R + shift <= 1.94
    old[fixed] += shift[fixed]
    v = ~fixed & (R < 1.975)
    old[v] = invert(
        R[v],
        R[v] + shift[v],
        R[v],
        lambda r: r - shift[v] * (1 - smooth((r - 1.94) / 0.035)),
    )
    unpert = old.copy()
    sel = old < CAP
    ph = th[sel, None] * np.arange(1, 7)
    S = x[0] + np.cos(ph) @ x[1:7] + np.sin(ph) @ x[7:13]
    shift = -0.1445 + 0.2155 * np.tanh(S / 0.2155 + np.arctanh(0.1445 / 0.2155))
    unpert[sel] = np.where(
        old[sel] < INNER + shift,
        INNER - 0.1,
        invert(
            np.full(len(S), INNER),
            np.full(len(S), CAP),
            old[sel],
            lambda r: r + inner_cut(r) * shift,
        ),
    )
    rr = unpert
    core = inner_cut(rr)
    u = np.clip((rr - 2.085) / (3.61 - 2.085), 0, 1)
    bump = (4 * u * (1 - u)) ** 4
    mask = np.zeros(len(rr), bool)
    for row in sheet_layout(INNER, 21):
        axis, cen, w, half, mid, mh, end, eh = row
        ax, h = sheet_apertures(rr, axis, half, mid, mh, end, eh)
        dtheta = abs(np.angle(np.exp(1j * (th - (np.pi + ax + bump * x[13])))))
        y = dtheta / (h + bump * x[14] + core * x[15])
        radial = abs((rr - cen) / w)
        mask |= (
            (radial < 1)
            & (y < 1)
            & (np.minimum(radial, 1) ** 80 + np.minimum(y, 1) ** 80 < 1)
        )
    out[j] = mask
    return out


def component(mask):
    n = mask.shape[1]
    labels, _ = ndimage.label(np.tile(mask, (1, 3)), structure=np.ones((3, 3), int))
    inside = labels[:, n : 2 * n] == labels[0, n]
    assert inside[0].all()
    assert not (
        ndimage.maximum_filter(inside, size=(3, 3), mode=("nearest", "wrap"))
        & mask
        & ~inside
    ).any()
    return inside


def sample(n, nt, hi, rec):
    r = np.linspace(1, hi, n)
    th = grid(nt, 0.221)
    z, g = fields(r, th)
    p, x = loads(rec)
    free = ~(material(z, p, x) | material(g, p, x))
    c = component(free)
    indices = np.where(c)[0]
    reach = r[indices].max()
    print(
        "mesh",
        n,
        nt,
        "max r",
        reach,
        "angle degrees near limit",
        np.degrees(th[np.where(c[np.max(indices)])[0]]).round(3).tolist()[:20],
        "both beyond native radius",
        bool(np.any(c & (abs(z) > 21) & (abs(g) > 21))),
        "max projected",
        max(abs(z[c]).max(), abs(g[c]).max()),
        flush=True,
    )
    return r, th, z, g, free, c


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, default=301)
    ap.add_argument("--nt", type=int, default=900)
    ap.add_argument("--max-r", type=float, default=4.2)
    ap.add_argument("--record", type=Path, default=REC)
    args = ap.parse_args()
    sample(args.n, args.nt, args.max_r, args.record)
