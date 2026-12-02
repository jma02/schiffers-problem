"""Enclose every matching obstacle using pressure and tangential pressure derivative.

Run with Python and NumPy, e.g. uv run --offline --no-project --python 3.11
--with numpy python -IB scratchpad/unconditional-round/165-wall-support.py
"""

from fractions import Fraction as F
from importlib import util
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from soft_disk_cert_ia import Cx, Iv, PI, const
from quantitative_m2_cert import verify_constants


def load_file(stem):
    spec = util.spec_from_file_location(stem, HERE / (stem + ".py"))
    module = util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


trace = load_file("162-trace")
trig = load_file("164-rectangle").midpoint_trig
hankel = load_file("164-hankel").hankel_points

A = F(19, 10)
ORDER = 16
START, END = 2.5, 32.0
MULTIPLIERS = [F(x) for x in ("2", "2.5", "3", "4", "5", "6", "8", "12", "20")]
# Both signs of the vertical coordinate follow by reflecting the experiment.
FACETS = [(0.5, 1.0, 5.0), (-0.25, 1.0, 3.0), (-0.5, 1.0, 3.125)]
TAIL_RADII = (F(5, 2), F(3), F(4), F(6), F(8), F(12), F(16))


def cconj(z):
    return Cx(z.re, -z.im)


def midpoint(z):
    return z.re.mid() + 1j * z.im.mid()


def dyadic_indices(ri, ti, nr, nt):
    ids_r, rev_r = np.unique(ri, return_inverse=True)
    ids_t, rev_t = np.unique(ti, return_inverse=True)
    lo = START + (END - START) * ids_r / nr
    hi = START + (END - START) * (ids_r + 1) / nr
    ang = Iv((PI * (2 * ids_t / nt - 1)).lo, (PI * (2 * (ids_t + 1) / nt - 1)).hi)
    return lo, hi, ang, rev_r, rev_t


def geometry(ri, ti, nr, nt, nx, ny):
    lo, hi, theta, ir, it = dyadic_indices(ri, ti, nr, nt)
    s, c = trig(theta)
    return Iv(lo, hi)[ir] * (nx * c + ny * s)[it]


def coefficients(ri, ti, nr, nt, nx, ny):
    lo, hi, theta, ir, it = dyadic_indices(ri, ti, nr, nt)
    sin, cos = trig(theta)
    beta, eta = (ny * cos - nx * sin)[it], (-ny * sin - nx * cos)[it]
    r = Iv(lo, hi)[ir]
    plane_sin, plane_cos = trig(r * cos[it])
    plane = Cx(plane_cos, plane_sin)
    left = hankel(lo, ORDER + 2)
    centers = hankel((lo + hi) / 2, ORDER + 1)
    modes = []
    for n in range(ORDER + 1):
        halfwidth = Iv((hi - lo) / 2)
        dh = (halfwidth * Iv(left[n + 1].absup())).hi
        ddh = (halfwidth * Iv(left[n + 2].absup())).hi
        deriv = -centers[1] if n == 0 else (centers[n - 1] - centers[n + 1]) * 0.5
        h = Cx(centers[n].re + Iv(-dh, dh), centers[n].im + Iv(-dh, dh))[ir]
        hd = Cx(deriv.re + Iv(-ddh, ddh), deriv.im + Iv(-ddh, ddh))[ir]
        sn, cn = trig(theta * n)
        b = hd * beta
        e = h * (eta * n / r)
        v = (h * cn[it]).timesi(n)
        dv = (b * cn[it] - e * sn[it]).timesi(n)
        # Covariance of the evaluation and its directional derivative.
        modes.append(
            (
                v,
                dv,
                h.abs2(),
                b.abs2() + e.abs2(),
                b * cconj(h),
                h,
                b,
                e,
                cn[it],
                sn[it],
            )
        )
    return plane, modes


def witnesses(rows, plane, modes, ny):
    """Choose a multiplier and complex linear functional per box. The numerical
    choices are subsequently verified over the whole closed box."""
    p = midpoint(plane)
    best = np.full(p.shape, -np.inf)
    selected = np.zeros(p.shape, dtype=int)
    l0, l1 = np.ones_like(p), np.zeros_like(p)
    approximate = np.array(
        [
            [midpoint(v), midpoint(dv), s.mid(), d.mid(), midpoint(b)]
            for v, dv, s, d, b, *_ in modes
        ]
    )
    for i, (lam, weights, t0) in enumerate(rows):
        w = np.array([q.mid() for q in weights])
        cv, cd, s, d, b = np.einsum("m,mjk->jk", w, approximate)
        s, d = s.real, d.real
        factor = -(lam.mid() + 1j) / 2
        m0, m1 = p + factor * cv, 1j * ny * p + factor * cd
        # adjugate of the two-by-two Gram matrix, followed by conjugation.
        budget = (1 + lam.mid() ** 2) * t0.mid() / 4
        score0 = abs(m0) - np.sqrt(np.maximum(budget * s, 0))
        use = score0 > best
        selected[use] = i
        best[use] = score0[use]
        l0[use] = 1
        l1[use] = 0
        for delta in (0.0, 0.015, 0.12):
            regularize = delta * (s + d)
            a = np.conj((d + regularize) * m0 - np.conj(b) * m1)
            z = np.conj((s + regularize) * m1 - b * m0)
            scale = np.maximum(abs(a) + abs(z), 1e-100)
            a, z = a / scale, z / scale
            var = s * abs(a) ** 2 + d * abs(z) ** 2 + 2 * (z * np.conj(a) * b).real
            score = abs(a * m0 + z * m1) - np.sqrt(np.maximum(var * budget, 0))
            use = score > best
            selected[use] = i
            best[use] = score[use]
            l0[use] = a[use]
            l1[use] = z[use]
    return selected, Cx(Iv(l0.real), Iv(l0.imag)), Cx(Iv(l1.real), Iv(l1.imag))


def choice(items, selected):
    return Iv(
        np.array([v.lo for v in items])[selected],
        np.array([v.hi for v in items])[selected],
    )


def cert_margin(rows, tails, plane, modes, nx, ny, jet_error=0.0):
    selected, a, z = witnesses(rows, plane, modes, ny)
    lam = choice([r[0] for r in rows], selected)
    t0 = choice([r[2] for r in rows], selected)
    center = Cx(Iv(0))
    var = Iv(0)
    # This bounds the norm of each omitted multiplier divided by
    # |H_n(r)|(1+n/r), for the center as well as its two-sided mode pair.
    grow = Iv(a.absup()) + Iv(z.absup()) * (2 * (abs(nx) + abs(ny)))
    for n, (_, _, _, _, _, h, b, e, cn, sn) in enumerate(modes):
        q = choice([row[1][n] for row in rows], selected)
        radial = a * h + z * b
        angular = z * e
        center = center + (radial * cn - angular * sn).timesi(n) * q
        var = var + q * (radial.abs2() + angular.abs2())
    inc = (a + z.timesi() * ny) * plane
    value = inc - center * Cx(lam, Iv(1)) * 0.5
    unc = (
        (1 + lam.sqr()).sqrt()
        * ((t0 * (var + grow.sqr() * tails[2, 2])).sqrt() + grow * tails[1, 1])
        / 2
    )
    if jet_error:
        unc = unc + Iv(jet_error) * (Iv(a.absup()) + Iv(z.absup()))
    return (Iv(value.abs2().sqrt().lo) - unc).lo


def certify_facet(rows, tail_table, facet, margin=cert_margin):
    nx, ny, edge = facet
    assert F(edge) ** 2 > F(START) ** 2 * (F(nx) ** 2 + F(ny) ** 2)
    nr, nt = 64, 128
    ri, ti = np.indices((nr, nt)).reshape(2, -1)
    previous = 0
    for depth in range(13):
        mask = geometry(ri, ti, nr, nt, nx, ny).hi >= edge
        ri, ti = ri[mask], ti[mask]
        unresolved = []
        for first in range(0, len(ri), 2048):
            end = min(first + 2048, len(ri))
            plane, modes = coefficients(ri[first:end], ti[first:end], nr, nt, nx, ny)
            lower_r = START + (END - START) * ri[first:end] / nr
            index = (
                np.searchsorted([v for v, _ in tail_table], lower_r, side="right") - 1
            )
            tails = {
                key: choice([table[key] for _, table in tail_table], index)
                for key in [(1, 1), (2, 2)]
            }
            m = margin(rows, tails, plane, modes, nx, ny)
            unresolved.extend((first + np.flatnonzero(~(m > 0))).tolist())
        print(
            f"normal ({nx:g},{ny:g}), level {depth}: {len(ri)} boxes tested, "
            f"{len(unresolved)} divided",
            flush=True,
        )
        previous += len(ri)
        if not unresolved:
            return previous
        ii = ri[unresolved]
        jj = ti[unresolved]
        ri = np.repeat(2 * ii, 4) + np.tile([0, 0, 1, 1], len(ii))
        ti = np.repeat(2 * jj, 4) + np.tile([0, 1, 0, 1], len(ii))
        nr *= 2
        nt *= 2
    lo, hi, theta, _, _ = dyadic_indices(ri[:1], ti[:1], nr, nt)
    raise ValueError(
        f"support {facet} unresolved at r={lo[0]}..{hi[0]}, "
        f"theta={theta.lo[0]}..{theta.hi[0]}"
    )


def certify(
    a=A, facets=FACETS, multipliers=MULTIPLIERS, mesh=F(1, 8),
    far_limit=F("0.840"), tail_radii=TAIL_RADII,
):
    verify_constants()
    rows, _ = trace.trace_data(a, multipliers, radius=F(START), order=ORDER)
    far = trace.far_bound(a, multipliers, radius=F(END), order=ORDER)
    assert far < far_limit <= 1
    print(f"Outside radius {END:g}: scattered amplitude < {far_limit}", flush=True)
    assert tail_radii[0] == F(START) and all(
        u < v for u, v in zip(tail_radii, tail_radii[1:])
    )
    assert all(F(float(r)) == r for r in tail_radii)
    table = [
        (
            float(r),
            {k: Iv(0, const(v).hi) for k, v in trace.tail_bounds(a, r, ORDER).items()},
        )
        for r in tail_radii
    ]
    for facet in facets:
        certify_facet(rows, table, facet)
    halfplanes = [
        (F(nx), F(sign * ny), F(edge)) for nx, ny, edge in facets for sign in (-1, 1)
    ]
    count, cells = load_file("163-grid").polygon_count(halfplanes, mesh)
    assert count <= 2
    print(
        f"Enclosing polygon: {cells} cells, at most {count} Dirichlet eigenvalues <= 1."
    )
    print(f"Certified one-wave uniqueness for kR <= {a}.")


if __name__ == "__main__":
    certify()
