"""Certify asymmetric supports after reflecting the experiment to fix one sine sign."""

from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np


def load_neighbour(filename):
    spec = spec_from_file_location(filename, Path(__file__).with_name(filename + ".py"))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


wall = load_neighbour("165-wall-support")
Iv, Cx = wall.Iv, wall.Cx


def direction_vectors(plane, modes, rows, ny):
    """Pick a real separating functional for each box using its midpoint."""
    approx = np.array(
        [
            [wall.midpoint(v), wall.midpoint(dv), s.mid(), d.mid(), wall.midpoint(b)]
            for v, dv, s, d, b, *_ in modes
        ]
    )
    p = wall.midpoint(plane)
    h, b, e, cn, sn = modes[2][5:]
    sine = wall.midpoint(h * sn)
    dsine = wall.midpoint(b * sn + e * cn)
    imag_column = np.stack([-sine.imag, sine.real, -dsine.imag, dsine.real], axis=1)
    best = np.full(len(p), -np.inf)
    selected = np.zeros(len(p), int)
    result = np.zeros((len(p), 4))
    for i, (lam, weights, t0) in enumerate(rows):
        w = np.array([q.mid() for q in weights])
        cv, cd, s, d, cross = np.einsum("m,mjk->jk", w, approx)
        s, d = s.real, d.real
        fac = -(lam.mid() + 1j) / 2
        m0, m1 = p + fac * cv, 1j * ny * p + fac * cd
        m = np.stack([m0.real, m0.imag, m1.real, m1.imag], axis=1)
        zero = np.zeros_like(s)
        gram = np.array(
            [
                [s, zero, cross.real, cross.imag],
                [zero, s, -cross.imag, cross.real],
                [cross.real, -cross.imag, d, zero],
                [cross.imag, cross.real, zero, d],
            ]
        ).transpose(2, 0, 1)
        col = np.sqrt(w[2]) * imag_column
        restricted = gram - col[:, :, None] * col[:, None, :]
        budget = (1 + lam.mid() ** 2) * t0.mid() / 4
        for matrix in (gram, restricted):
            reg = 1e-4 * (np.abs(s) + np.abs(d))
            regularized = matrix + reg[:, None, None] * np.eye(4)
            vec = np.linalg.solve(regularized, m[:, :, None])[:, :, 0]
            size = np.maximum(np.linalg.norm(vec, axis=1), 1e-30)
            vec = vec / size[:, None]
            var = (
                np.einsum("pi,pij,pj->p", vec, gram, vec)
                - np.maximum(0, (vec * col).sum(axis=1)) ** 2
            )
            diff = (vec * m).sum(axis=1) - np.sqrt(np.maximum(0, var * budget))
            take = diff > best
            best[take], selected[take], result[take] = diff[take], i, vec[take]
    return (
        selected,
        Cx(Iv(result[:, 0]), Iv(-result[:, 1])),
        Cx(Iv(result[:, 2]), Iv(-result[:, 3])),
    )


def half_ball_margin(rows, tails, plane, modes, nx, ny):
    """Lower support of the real functional on the coefficient half-ball."""
    selected, a, z = direction_vectors(plane, modes, rows, ny)
    lam = wall.choice([r[0] for r in rows], selected)
    t0 = wall.choice([r[2] for r in rows], selected)
    center = Cx(Iv(0))
    var = Iv(0)
    for n, (_, _, _, _, _, h, b, e, cn, sn) in enumerate(modes):
        weight = wall.choice([row[1][n] for row in rows], selected)
        radial, angular = a * h + z * b, z * e
        center = center + (radial * cn - angular * sn).timesi(n) * weight
        var = var + weight * (radial.abs2() + angular.abs2())
        if n == 2:
            sine = radial * sn + angular * cn
            positive = Iv(np.maximum(0.0, -sine.im.hi))
            var = var - weight * positive.sqr()
    # The variance upper bound remains valid if its interval lower endpoint is negative.
    var = Iv(np.zeros_like(var.hi), np.maximum(0, var.hi))
    inc = (a + z.timesi() * ny) * plane
    value = inc - center * Cx(lam, Iv(1)) * 0.5
    grow = Iv(a.absup()) + Iv(z.absup()) * (2 * (abs(nx) + abs(ny)))
    unc = (
        (1 + lam.sqr()).sqrt()
        * ((t0 * (var + grow.sqr() * tails[2, 2])).sqrt() + grow * tails[1, 1])
        * 0.5
    )
    return (value.re - unc).lo


def support_margin(rows, tails, plane, modes, nx, ny):
    # Most distant boxes already pass the full-ball complex-modulus test.
    margin = wall.cert_margin(rows, tails, plane, modes, nx, ny)
    pending = ~(margin > 0)
    if np.any(pending):
        subset = [tuple(entry[pending] for entry in mode) for mode in modes]
        tail_subset = {key: value[pending] for key, value in tails.items()}
        margin[pending] = half_ball_margin(
            rows, tail_subset, plane[pending], subset, nx, ny
        )
    return margin


def run(radius, facets, mesh):
    wall.verify_constants()
    rows, _ = wall.trace.trace_data(
        radius, wall.MULTIPLIERS, radius=F(wall.START), order=wall.ORDER
    )
    far = wall.trace.far_bound(
        radius, wall.MULTIPLIERS, radius=F(wall.END), order=wall.ORDER
    )
    assert far < 1
    anchors = tuple(F(x, 8) for x in range(20, 33)) + tuple(map(F, (6, 8, 12, 16)))
    tails = [
        (
            float(r),
            {
                k: Iv(0, wall.const(v).hi)
                for k, v in wall.trace.tail_bounds(radius, r, wall.ORDER).items()
            },
        )
        for r in anchors
    ]
    for facet in facets:
        wall.certify_facet(rows, tails, facet, margin=support_margin)
    count, cells = wall.load_file("163-grid").polygon_count(facets, mesh)
    assert count <= 2
    print(f"Certified kR <= {radius} on {cells} grid cells.")


RADIUS = F(397, 200)
FACETS = [
    (-0.75, 1.0, 3.828125),
    (-0.625, -1.0, 3.578125),
    (-0.375, 1.0, 3.046875),
    (-0.25, -1.0, 3.1640625),
    (-0.1875, 1.0, 3.15625),
    (0.46875, -1.0, 5.0390625),
    (0.5, 1.0, 4.953125),
]

if __name__ == "__main__":
    run(RADIUS, FACETS, F(1, 12))
