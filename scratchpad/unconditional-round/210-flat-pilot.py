"""Floating finite-order separation at the three flat contacts of 207-curvature."""

import argparse

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import linprog
from scipy.special import h1vp, hankel1, jv, jvp


def sym(a, b):
    return (np.outer(a, b) + np.outer(b, a)) / 2


POINTS = {
    "forward": (351 / 64, 0, 1, 0),
    "front-oblique": (27 / 8, 391 / 128, 5 / 16, 1),
    "rear-oblique": (-7 / 16, 1785 / 512, -9 / 32, 1),
}


def model(order, point, nodes=96):
    a = 2.19
    x, y, nx, ny = POINTS[point]
    r, angle_p = np.hypot(x, y), np.arctan2(y, x)
    tx, ty = ny / np.hypot(nx, ny), -nx / np.hypot(nx, ny)
    tr, tang = (tx * x + ty * y) / r, (-tx * y + ty * x) / r
    theta = 2 * np.pi * np.arange(nodes) / nodes
    modes = [("c", 0)] + [(parity, n) for n in range(1, order + 1) for parity in ("c", "s")]
    basis, derivative, contact = [], [], []
    for parity, n in modes:
        angle = np.cos(n * theta) if parity == "c" else np.sin(n * theta)
        scale = 1 / np.sqrt(1 + n)
        h = hankel1(n, r) / hankel1(n, a) * scale
        hp = h1vp(n, r) / hankel1(n, a) * scale
        hpp = h1vp(n, r, 2) / hankel1(n, a) * scale
        basis.append(angle * scale)
        derivative.append(angle * scale * a * h1vp(n, a) / hankel1(n, a))
        sn, cs = np.sin(n * angle_p), np.cos(n * angle_p)
        y0, yp = (cs, -n * sn) if parity == "c" else (sn, n * cs)
        first = tr * hp * y0 + tang / r * h * yp
        second = (tr**2 * hpp + tang**2 * (hp / r - (n / r)**2 * h)) * y0
        second += 2 * tang * tr * (hp / r - h / r**2) * yp
        contact.append((h * y0, first, second))
    incident = np.exp(1j * a * np.cos(theta))
    basis, derivative, contact = map(np.transpose, (basis, derivative, contact))
    f = np.column_stack([incident, basis, 1j * basis])
    g = np.column_stack([1j * a * np.cos(theta) * incident, derivative, 1j * derivative])
    incoming_contact = np.exp(1j * x) * np.array([1, 1j * tx, -tx**2])
    wall = np.column_stack([incoming_contact, contact, 1j * contact])
    # Eliminate both real rows of each of the three complex contact equations.
    kernel = null_space(np.vstack((wall.real, wall.imag)))
    f, g = f @ kernel, g @ kernel
    n = np.abs(np.fft.fftfreq(nodes, 1 / nodes)).astype(int)
    d = a * jvp(n, a) / jv(n, a)
    D = np.fft.ifft(d[:, None] * np.fft.fft(np.eye(nodes), axis=0), axis=0).real
    return f, g, D, d[0]


def matrices(order, point):
    f, g, D, d0 = model(order, point)
    count = f.shape[0]
    rf = D @ f
    optical = sum(sym(x.real, y.imag) - sym(x.imag, y.real) for x, y in zip(f, g)) / count
    energies, pointwise = [], []
    for phase in np.pi * np.arange(12) / 12:
        rot = np.exp(1j * phase)
        u, v, h = (np.real(rot * arr) for arr in (f, g, rf))
        energies.append((u.T @ (v - h) + (v - h).T @ u) / (2 * count))
        squares = np.einsum("ni,nj->nij", u, u)
        dsquares = (D @ squares.reshape(count, -1)).reshape(squares.shape)
        for i in range(0, count, 6):
            pointwise.append(4 * sym(u[i], v[i]) - 2 * sym(u[i], h[i]) - dsquares[i] - d0 * squares[i])
    return [optical, -optical, *energies], pointwise


def separate(matrices, rounds=400):
    # Each native quadratic form must be nonnegative. A negative-definite
    # nonnegative combination on the contact subspace excludes this truncation.
    mats = np.array([-m / np.linalg.norm(m, 2) for m in matrices])
    nmat = len(mats)
    dimension = mats.shape[1]
    directions = list(np.eye(dimension))
    cuts = []
    best = -np.inf
    best_weights = None
    for it in range(rounds):
        u = np.array(directions)
        quadratic = np.einsum("ki,aij,kj->ka", u, mats, u, optimize=True)
        cuts.extend(np.column_stack([-quadratic, np.ones(len(u))]))
        lp = linprog(np.r_[np.zeros(nmat), -1.0], A_ub=cuts, b_ub=np.zeros(len(cuts)),
                     A_eq=[np.r_[np.ones(nmat), 0.0]], b_eq=[1.0],
                     bounds=[(0, None)] * nmat + [(None, None)], method="highs")
        if not lp.success:
            raise RuntimeError(lp.message)
        weights = lp.x[:-1]
        val, vec = np.linalg.eigh(np.einsum("a,aij->ij", weights, mats))
        if val[0] > best:
            best, best_weights = val[0], weights
        if val[0] > 1e-6 or lp.x[-1] < 1e-7:
            break
        directions = vec[:, :5].T
    return best, lp.x[-1], np.count_nonzero(best_weights > 1e-8), it + 1


def disk_check(order):
    a, radius = 2.19, 1.1
    nodes = 96
    x = 2 * np.pi * np.arange(nodes) / nodes
    n = np.arange(order + 1)
    w = np.where(n == 0, 1, 2)
    b = -1j**n * jv(n, radius) / hankel1(n, radius)
    co = np.cos(x[:, None] * n) * w
    f = np.exp(1j * a * np.cos(x)) + co @ (b * hankel1(n, a))
    g = 1j * a * np.cos(x) * np.exp(1j * a * np.cos(x)) + co @ (b * a * h1vp(n, a))
    idx = np.abs(np.fft.fftfreq(nodes, 1 / nodes)).astype(int)
    d = a * jvp(idx, a) / jv(idx, a)
    work = lambda v: np.fft.ifft(d * np.fft.fft(v)).real
    smallest = np.inf
    for phase in np.pi * np.arange(48) / 48:
        z = np.exp(1j * phase)
        u, v = (z * f).real, (z * g).real
        q = 4 * u * v - 2 * u * work(u) - work(u**2) - d[0] * u**2
        smallest = min(smallest, q.min())
    return smallest


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--order", type=int, default=8)
    parser.add_argument("--point", choices=POINTS, default="forward")
    parser.add_argument("--rounds", type=int, default=400)
    args = parser.parse_args()
    old, pointwise = matrices(args.order, args.point)
    print("Sampled minimum on the radius-1.1 physical disk:", disk_check(18), flush=True)
    for label, bank in [("native energies and optical", old), ("with pointwise tests", old + pointwise)]:
        print(label, separate(bank, args.rounds), flush=True)
