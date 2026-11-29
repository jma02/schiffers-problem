"""Search for detached common zero walls in planar Dirichlet disk resonators.

Run with OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_ring_doublet.py.
Lengths use the circumradius of the circle of disk centers. The incoming plane
wave has unit amplitude. Disk-local Fourier modes and Graf translations implement
a spectral multiple-scattering solver. The candidate wall is in the central fluid.
"""

import numpy as np
from scipy.linalg import solve, svdvals, block_diag
from scipy.optimize import minimize_scalar, root
from scipy.special import hankel1, jv, jvp, jn_zeros

COUNT = 7
PHI = 2 * np.pi * np.arange(COUNT) / COUNT
CENTERS = np.exp(1j * PHI)
INCIDENCE = 0.19
FIRST_DIPOLE = jn_zeros(1, 1)[0]


class DiskRing:
    def __init__(self, fill, order, k):
        self.a = fill * np.sin(np.pi / COUNT)
        self.order, self.k = order, k
        self.m = m = np.arange(-order, order + 1)
        self.h = hankel1(m, k * self.a)
        self.j = jv(m, k * self.a)
        diff = m[None, :] - m[:, None]
        index = np.arange(-2 * order, 2 * order + 1)
        blocks = [np.eye(m.size)]
        for offset in range(1, COUNT):
            trans = CENTERS[0] - CENTERS[offset]
            htrans = hankel1(index, k * abs(trans))
            kernel = htrans[diff + 2 * order] * np.exp(1j * diff * np.angle(trans))
            blocks.append(
                self.j[:, None]
                * kernel
                * (np.exp(-1j * m * PHI[offset]) / self.h)[None, :]
            )
        self.system = COUNT * np.fft.ifft(blocks, axis=0)

    def partial_strength(self):
        return svdvals(self.system[1])[-1]

    def illuminate(self, alpha):
        m = self.m
        local_directions = PHI[:, None] - alpha
        inc = (
            (1j**m)
            * np.exp(1j * m * local_directions)
            * self.j
            * np.exp(1j * self.k * np.cos(local_directions))
        )
        loads = np.fft.fft(-inc, axis=0)
        self.local_fft = np.array(
            [solve(block, b) for block, b in zip(self.system, loads)]
        )
        self.local = np.fft.ifft(self.local_fft, axis=0)
        self.alpha = alpha

    def center_coefficients(self, count):
        n = np.arange(-count, count + 1)
        diff = self.m[None, :] - n[:, None]
        ran = self.order + count
        seq = hankel1(np.arange(-ran, ran + 1), self.k)
        translated = (-1.0) ** diff * seq[diff + ran] / self.h[None, :]
        return 1j**n * np.exp(-1j * n * self.alpha) + np.sum(
            self.local_fft[n % COUNT, :] * translated, axis=1
        )

    def direct_field(self, z):
        u = np.exp(1j * self.k * np.real(z * np.exp(-1j * self.alpha)))
        for j, center in enumerate(CENTERS):
            diff = (z - center) * np.exp(-1j * PHI[j])
            modes = hankel1(self.m, self.k * np.abs(diff)[:, None]) * np.exp(
                1j * np.angle(diff)[:, None] * self.m
            )
            u += modes @ (self.local[j] / self.h)
        return u

    def boundary_error(self, count=224):
        t = 2 * np.pi * (np.arange(count) + 0.351) / count
        return max(
            np.max(np.abs(self.direct_field(c * (1 + self.a * np.exp(1j * t)))))
            for c in CENTERS
        )


def resonance(fill, order, interval):
    def f(k):
        return DiskRing(fill, order, k).partial_strength()

    res = minimize_scalar(
        f, bounds=interval, method="bounded", options={"xatol": 2e-13}
    )
    return res.x, res.fun


def best_radial_trace(k, coef, angles):
    """Minimize absolute field along each ray in a fixed band about the dipole node."""
    m = np.arange(len(coef)) - len(coef) // 2
    e = np.exp(1j * angles[:, None] * m) * coef
    radial = np.linspace(0.85 * FIRST_DIPOLE, 1.15 * FIRST_DIPOLE, 65)
    modes = jv(m, radial[:, None])
    values = e @ modes.T
    idx = np.argmin(abs(values), axis=1)

    def field(row, x):
        return row @ jv(m, x)

    xx = []
    for row, i in zip(e, idx):
        bounds = (radial[max(i - 1, 0)], radial[min(i + 1, len(radial) - 1)])
        xx.append(
            minimize_scalar(
                lambda x: abs(field(row, x)) ** 2,
                bounds=bounds,
                method="bounded",
                options={"xatol": 2e-13},
            ).x
        )
    x = np.array(xx)
    for _ in range(3):
        u = np.sum(e * jv(m, x[:, None]), axis=1)
        ux = np.sum(e * jvp(m, x[:, None]), axis=1)
        uxx = np.sum(e * jvp(m, x[:, None], 2), axis=1)
        curvature = abs(ux) ** 2 + np.real(u.conj() * uxx)
        update = np.real(u.conj() * ux) / np.maximum(curvature, 1.0e-30)
        x = np.clip(x - np.clip(update, -0.01, 0.01), radial[0], radial[-1])
    trace = np.sum(e * jv(m, x[:, None]), axis=1)
    return x / k, trace


def inspect(fill, order, k, alpha=INCIDENCE, angular=192, full=True):
    ring = DiskRing(fill, order, k)
    ring.illuminate(alpha)
    coef = ring.center_coefficients(34)
    m = np.arange(-34, 35)
    angles = 2 * np.pi * np.arange(angular) / angular
    rad, trace = best_radial_trace(k, coef, angles)
    # Frobenius-normalized singular values of the two real quadratures on an interior guard circle.
    guard = np.exp(1j * angles[:, None] * m) @ (coef * jv(m, 1.84))
    scales = svdvals(np.array([guard.real, guard.imag])) / np.sqrt(angular)
    scale = np.linalg.norm(scales)
    if full:
        check = ring.direct_field(rad * np.exp(1j * angles))
        wall = ring.boundary_error()
    else:
        check = trace
        wall = np.nan
    return np.array(
        [
            k,
            scale,
            scales[1] / scales[0],
            np.min(k * rad),
            np.max(k * rad),
            np.sqrt(np.mean(abs(trace) ** 2)) / scale,
            np.max(abs(trace)) / scale,
            np.max(abs(trace)),
            np.max(abs(trace - check)),
            wall,
        ]
    )


def scan(fill=0.68, order=12):
    ks = np.arange(6.0, 16.0, 0.05)
    strength = np.array([DiskRing(fill, order, k).partial_strength() for k in ks])
    for i in range(1, len(ks) - 1):
        if strength[i] < min(strength[i - 1], strength[i + 1]):
            k, s = resonance(fill, order, (ks[i - 1], ks[i + 1]))
            print(
                "resonance",
                fill,
                k,
                s,
                inspect(fill, order, k, angular=48, full=False),
                flush=True,
            )


def add_central_disk(ring, angular=256):
    """Solve a second exterior problem with an additional disk of radius j11/k.

    Solve each cyclic symmetry block with central multipoles of matching order.
    The reported directivity excludes the common sqrt(2/(pi*k))*exp(-i*pi/4).
    """
    k, m, alpha = ring.k, ring.m, ring.alpha
    n = m.copy()
    h = hankel1(n, FIRST_DIPOLE)
    j = jv(n, FIRST_DIPOLE)
    diff = n[None, :] - m[:, None]
    seq = hankel1(np.arange(-2 * ring.order, 2 * ring.order + 1), k)
    trans = seq[diff + 2 * ring.order]
    # The two translation operators use the opposite center direction.
    ring_from_center = COUNT * ring.j[:, None] * trans / h[None, :]
    center_from_ring = j[:, None] * trans.T / ring.h[None, :]
    rhs_center = -j * 1j**n * np.exp(-1j * n * alpha)
    fft = np.empty_like(ring.local_fft)
    central = np.empty(n.size, complex)
    for p in range(COUNT):
        ix = np.flatnonzero(n % COUNT == p)
        system = np.block(
            [
                [ring.system[p], ring_from_center[:, ix]],
                [center_from_ring[ix, :], np.eye(len(ix))],
            ]
        )
        rhs = np.r_[ring.system[p] @ ring.local_fft[p], rhs_center[ix]]
        result = solve(system, rhs)
        fft[p], central[ix] = result[: m.size], result[m.size :]
    theta = 2 * np.pi * np.arange(angular) / angular
    plane = np.exp(-1j * k * np.cos(theta[:, None] - PHI))
    directions = np.exp(1j * theta[:, None] * m) * (-1j) ** m
    local_phase = np.exp(-1j * PHI[:, None] * m) / ring.h

    def far(local):
        return np.sum(plane * ((directions) @ (local * local_phase).T), axis=1)

    delta = far(np.fft.ifft(fft - ring.local_fft, axis=0)) + directions @ (central / h)
    native = far(ring.local)
    return (
        np.max(abs(delta)),
        np.max(abs(delta)) / np.max(abs(native)),
        np.linalg.norm(delta) / np.linalg.norm(native),
    )


def fitted_wall(ring, degree, count=512):
    angles = 2 * np.pi * np.arange(count) / count
    rad, _ = best_radial_trace(ring.k, ring.center_coefficients(48), angles)
    modes = np.arange(-degree, degree + 1)
    series = np.fft.fft(rad) / count
    return lambda theta: np.real(
        np.exp(1j * theta[:, None] * modes) @ series[modes % count]
    )


def joined(
    ring,
    radius,
    central_order,
    check=True,
    symmetric=False,
    strength=False,
    observations=1024,
):
    """Solve the augmented geometry from its original plane-wave forcing.

    Project the central wall equation by Fourier testing on its polar parameter;
    then verify traces directly by summing outgoing waves on fresh off-grid points.
    """
    k, alpha, m = ring.k, ring.alpha, ring.m
    n = np.arange(-central_order, central_order + 1)
    scale_radius = radius(np.arange(256) * 2 * np.pi / 256).mean()
    h = hankel1(n, k * scale_radius)
    reg_order = max(52, central_order + 12)
    q = np.arange(-reg_order, reg_order + 1)
    angular_count = COUNT * ((6 * central_order + COUNT) // COUNT)
    t = 2 * np.pi * np.arange(angular_count) / angular_count
    rt = radius(t)
    z = rt * np.exp(1j * t)
    reg = jv(q, k * rt[:, None]) * np.exp(1j * t[:, None] * q)
    out = hankel1(n, k * rt[:, None]) * np.exp(1j * t[:, None] * n) / h

    def test(arr):
        return np.fft.fft(arr, axis=0)[n % len(t)] / len(t)

    reg, out = test(reg), test(out)
    shp = len(m) * COUNT
    a = np.zeros((shp + len(n), shp + len(n)), complex)
    a[:shp, :shp] = block_diag(*ring.system)
    a[shp:, shp:] = out
    maxdiff = reg_order + ring.order
    seq = hankel1(np.arange(-maxdiff, maxdiff + 1), k)
    local = PHI[:, None] - alpha
    incident = (
        (1j**m) * np.exp(1j * m * local) * ring.j * np.exp(1j * k * np.cos(local))
    )
    loads = np.fft.fft(-incident, axis=0).ravel()
    for p in range(COUNT):
        rows = np.arange(p * len(m), (p + 1) * len(m))
        ix = np.flatnonzero(n % COUNT == p)
        iq = np.flatnonzero(q % COUNT == p)
        trans = seq[n[ix][None, :] - m[:, None] + maxdiff]
        a[np.ix_(rows, shp + ix)] = COUNT * ring.j[:, None] * trans / h[ix]
        zero_from_disks = seq[q[iq][:, None] - m[None, :] + maxdiff] / ring.h
        a[shp:, rows] = reg[:, iq] @ zero_from_disks
    rhs = np.r_[loads, test(-np.exp(1j * k * np.real(z * np.exp(-1j * alpha))))]
    if symmetric:
        sol = np.empty_like(rhs)
        for p in range(COUNT):
            ix = np.r_[
                np.arange(p * len(m), (p + 1) * len(m)),
                shp + np.flatnonzero(n % COUNT == p),
            ]
            if strength:
                if p == 1:
                    return svdvals(a[np.ix_(ix, ix)])[-1]
            else:
                sol[ix] = solve(a[np.ix_(ix, ix)], rhs[ix])
    else:
        sol = solve(a, rhs)
    solved_local = np.fft.ifft(sol[:shp].reshape(COUNT, -1), axis=0)
    central = sol[shp:] / h
    t = 2 * np.pi * np.arange(observations) / observations

    def directivity(local):
        phase = np.exp(-1j * PHI[:, None] * m) / ring.h
        radiation = np.exp(-1j * k * np.cos(t[:, None] - PHI))
        waves = np.exp(1j * t[:, None] * m) * (-1j) ** m
        return (radiation * (waves @ (local * phase).T)).sum(axis=1)

    delta = (
        directivity(solved_local - ring.local)
        + (np.exp(1j * t[:, None] * n) * (-1j) ** n) @ central
    )
    base = directivity(ring.local)
    far = np.linalg.norm(delta) / np.linalg.norm(base)
    if not check:
        return far, np.nan, np.nan, np.nan

    def total(z):
        v = np.exp(1j * k * np.real(z * np.exp(-1j * alpha)))
        v += (
            hankel1(n, k * abs(z)[:, None]) * np.exp(1j * np.angle(z)[:, None] * n)
        ) @ central
        for c, phase, weights in zip(CENTERS, PHI, solved_local):
            d = (z - c) * np.exp(-1j * phase)
            v += (
                hankel1(m, k * abs(d)[:, None]) * np.exp(1j * np.angle(d)[:, None] * m)
            ) @ (weights / ring.h)
        return v

    t = 2 * np.pi * (np.arange(257) + 0.372) / 257
    new = radius(t) * np.exp(1j * t)
    t2 = 2 * np.pi * (np.arange(101) + 0.217) / 101
    original = (CENTERS[:, None] * (1 + ring.a * np.exp(1j * t2))).ravel()
    return (
        far,
        np.max(abs(total(new))),
        np.max(abs(total(original))),
        np.max(abs(ring.direct_field(new))),
    )


def vortices(ring, count=384):
    c = ring.center_coefficients(48)
    n = np.arange(-48, 49)
    t = 2 * np.pi * np.arange(count + 1) / count
    r, u = best_radial_trace(ring.k, c, t)
    x = ring.k * r
    angular = c * np.exp(1j * t[:, None] * n)
    ux = np.sum(angular * jvp(n, x[:, None]), axis=1)
    sign = np.imag(np.conj(ux) * u)
    roots = []
    for i in np.where(sign[:-1] * sign[1:] < 0)[0]:

        def terms(v):
            xm, tv = v
            g = c * np.exp(1j * tv * n)
            j = jv(n, xm)
            return g @ j, g @ jvp(n, xm), (1j * n * g) @ j

        def F(v):
            u = terms(v)[0]
            return np.array([u.real, u.imag])

        def df(v):
            _, ux, ut = terms(v)
            return np.array([[ux.real, ut.real], [ux.imag, ut.imag]])

        result = root(
            F, [0.5 * (x[i] + x[i + 1]), 0.5 * (t[i] + t[i + 1])], jac=df, tol=1.0e-11
        )
        xm, tv = result.x
        u, ur, ut = terms(result.x)
        if abs(u) < 1e-8 and t[i] - 1e-8 <= tv <= t[i + 1] + 1e-8:
            roots.append(
                (
                    xm,
                    tv,
                    np.sign(np.imag(np.conj(ur) * ut)),
                    abs(np.imag(np.conj(ur) * ut)) / (abs(ur) * abs(ut)),
                )
            )
    return np.array(roots)


def set_count(number):
    global COUNT, PHI, CENTERS
    COUNT = number
    PHI = 2 * np.pi * np.arange(number) / number
    CENTERS = np.exp(1j * PHI)


RESONANT_K = 11.8105891266834
MEAN_CHANGE = -0.00069484176068195


def fifteen_disks(order, k=RESONANT_K):
    set_count(15)
    ring = DiskRing(0.8, order, k)
    ring.illuminate(0.38 * np.pi / 15)
    return ring


def corrugation(theta, change=MEAN_CHANGE):
    return (FIRST_DIPOLE / RESONANT_K) * (1 + change + 0.01 * np.cos(15 * theta))


def verify():
    ring = fifteen_disks(44)
    print(
        "central order, relative far field, joined insert residual, joined ring residual, native field on insert",
        flush=True,
    )
    for order in [70, 100, 130, 160, 180]:
        print(order, *joined(ring, corrugation, order, symmetric=True), flush=True)
    print(
        "full coupled solve, 2048 observation angles",
        joined(ring, corrugation, 130, symmetric=False, observations=2048),
        flush=True,
    )
    print(
        "ring by itself, worst sampled boundary trace",
        ring.boundary_error(),
        flush=True,
    )


def trace_search():
    for count, fill, k, alpha in [
        (7, 0.68, 8.9427588342, 0.19),
        (13, 0.8, 12.09264438959, 0.38 * np.pi / 13),
        (15, 0.8, RESONANT_K, 0.38 * np.pi / 15),
    ]:
        set_count(count)
        ring = DiskRing(fill, 34, k)
        ring.illuminate(alpha)
        report = inspect(fill, 34, k, alpha, angular=384)
        print(
            "disk count, guard RMS, quadrature ratio, pointwise best max trace",
            count,
            *report[[1, 2, 7]],
            flush=True,
        )
        for nodes in (384, 768):
            roots = vortices(ring, nodes)
            print(
                "root-search angles, positive roots, negative roots, minimum transversality",
                nodes,
                np.count_nonzero(roots[:, 2] > 0),
                np.count_nonzero(roots[:, 2] < 0),
                min(roots[:, 3]),
                flush=True,
            )
        wall = fitted_wall(ring, 24)
        print(
            "degree-24 native wall fit, relative far field and trace checks",
            joined(ring, wall, 42),
            flush=True,
        )


def detune():
    base = FIRST_DIPOLE / RESONANT_K
    for delta in (0.0, 1e-7, 1e-5, 0.001, 0.03, 0.15):
        ring = fifteen_disks(30, RESONANT_K + delta)
        report = inspect(0.8, 30, ring.k, ring.alpha, angular=64, full=False)
        changes = []
        for scale in (0.95, 1.0, 1.05):

            def radius(t):
                return np.full(len(t), scale * base)

            changes.append(joined(ring, radius, 30, check=False, symmetric=True)[0])
        print(
            "frequency offset, guard RMS, quadrature ratio, circle error for 0.95x, 1x, 1.05x",
            delta,
            *report[1:3],
            *changes,
            flush=True,
        )
    ring = fifteen_disks(44)
    for delta in (-1.0e-7, 0.0, 1.0e-7):

        def radius(t):
            return corrugation(t, MEAN_CHANGE + delta)

        print(
            "corrugated mean perturbation, relative far field",
            delta,
            joined(ring, radius, 130, check=False, symmetric=True)[0],
            flush=True,
        )


def optimize_mean():
    # Track the dipole-sector singular value before minimizing the physical far field.
    # Coarse scans of the latter give a nearly flat curve outside a narrow resonance.
    current = 0.0
    for outer, central in [(20, 28), (24, 40), (30, 54), (36, 70), (40, 86)]:
        ring = fifteen_disks(outer)

        def scored(shift, strength=False):
            def radius(t):
                return corrugation(t, shift)

            return joined(
                ring, radius, central, check=False, symmetric=True, strength=strength
            )

        if current == 0.0:
            current = minimize_scalar(
                lambda x: scored(x, True),
                bounds=(-0.02, 0.02),
                method="bounded",
                options={"xatol": 1e-13},
            ).x
        for step in (1e-5, 1e-7, 1e-9, 1e-10, 1e-11):
            lo, mid, hi = [
                scored(current + offset * step, True) ** 2 for offset in (-1, 0, 1)
            ]
            update = 0.5 * step * (lo - hi) / (lo - 2 * mid + hi)
            current += np.clip(update, -step, step)
        result = minimize_scalar(
            lambda t: scored(current + t)[0],
            bounds=(-5e-12, 5e-12),
            method="bounded",
            options={"xatol": 1e-16},
        )
        current += result.x
        print(
            "native order, insert order, mean perturbation, minimum far field",
            outer,
            central,
            current,
            result.fun,
            flush=True,
        )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    choices = {
        "verify": verify,
        "traces": trace_search,
        "detune": detune,
        "optimize": optimize_mean,
        "scan": scan,
    }
    parser.add_argument("experiment", choices=choices, nargs="?", default="verify")
    choices[parser.parse_args().experiment]()
