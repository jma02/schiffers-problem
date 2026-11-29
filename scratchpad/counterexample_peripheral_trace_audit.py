"""Resolve native zeros, their Jacobians and remaining angular trace errors."""

import json
import numpy as np
from scipy.special import hankel1, jv, jvp
from scipy.linalg import svdvals
import counterexample_peripheral_shapes as p
from counterexample_ring_doublet import best_radial_trace, vortices


def run(record, n, ratio, angular_count):
    p.configure(record["family"])
    p.LIMIT = record["limit"]
    degree = record["degree"]
    wall_degree = (len(record["wall"]) - 1) // 2
    model = p.Model(
        degree, n, 48, source_ratio=ratio, owner_offset=0.319, wall_degree=wall_degree
    )
    x = np.r_[np.array(record["outer"]).ravel(), record["wall"]]
    model.evaluate(x)
    sources, charges = model.sources, model.weights

    class Center:
        k = p.K

        def center_coefficients(self, order):
            m = np.arange(-order, order + 1)
            return (1j**m) * np.exp(-1j * m * p.ALPHA) + (
                hankel1(m, p.K * abs(sources)[:, None])
                * np.exp(-1j * np.angle(sources)[:, None] * m)
            ).T @ charges

    center = Center()
    roots = vortices(center, angular_count)
    c = center.center_coefficients(48)
    m = np.arange(-48, 49)
    theta = p.grid(916, 0.297)
    free, u = best_radial_trace(p.K, c, theta)
    g = c * np.exp(1j * theta[:, None] * m)
    grad = np.sum(g * jvp(m, p.K * free[:, None]), axis=1)
    perp = np.imag(grad.conj() * u) / abs(grad)
    radius = (p.FIRST_DIPOLE + p.wall_basis(theta, wall_degree) @ record["wall"]) / p.K
    onwall = np.sum(g * jv(m, p.K * radius[:, None]), axis=1)
    signed13=2*np.mean(np.exp(-13j*theta)*perp)
    print('signed 13th cosine/sine, full RMS',signed13.real,-signed13.imag,np.mean(perp**2)**.5,flush=True)
    amps = np.abs(np.fft.rfft(perp)) ** 2
    amps[1:-1] *= 2
    amps /= sum(amps)
    uamps = np.abs(np.fft.fft(onwall)) ** 2
    uamps /= sum(uamps)
    signed = np.fft.fftfreq(len(uamps), 1 / len(uamps)).astype(int)
    jac = []
    for x, t, sg, _ in roots:
        gg = c * np.exp(1j * t * m)
        ar = p.K * (gg @ jvp(m, x))
        at = (p.K / x) * ((1j * m * gg) @ jv(m, x))
        J = np.array([[ar.real, at.real], [ar.imag, at.imag]])
        sig = svdvals(J)
        jac.append(
            [x / p.K, t, sg, sig[-1], sig[0], np.linalg.det(J), sig[-1] / sig[0]]
        )
    jac = np.array(jac)
    ind = np.argmin(jac[:, 3])
    print(
        "resolution, roots +/-, minimum-sigma root [physical r, angle, degree, sigma_min, sigma_max, determinant, ratio]",
        n,
        sum(roots[:, 2] > 0),
        sum(roots[:, 2] < 0),
        jac[ind],
        flush=True,
    )
    print(
        "extrema sigma_min and determinant magnitude",
        jac[:, 3].min(),
        jac[:, 3].max(),
        min(abs(jac[:, 5])),
        max(abs(jac[:, 5])),
        flush=True,
    )
    ii = np.argsort(amps)[-5:][::-1]
    jj = np.argsort(uamps)[-6:][::-1]
    print(
        "perpendicular harmonic/power fraction",
        [(int(i), round(amps[i], 6)) for i in ii],
        "resolved complex wall harmonic/power fraction",
        [(int(signed[i]), round(uamps[i], 6)) for i in jj],
        flush=True,
    )
    return jac


if __name__ == "__main__":
    records = json.loads(
        (p.HERE / "counterexample_peripheral_shape_candidates.json").read_text()
    )
    for i, r in enumerate(records):
        print("candidate", i, flush=True)
        a = run(r, 64, 0.72, 512)
        b = run(r, 86, 0.75, 1024)
        dr = abs(a[:, 0] - b[:, 0]).max()
        dt = abs(a[:, 1] - b[:, 1]).max()
        print("maximum change in physical radii and angles", dr, dt, flush=True)
