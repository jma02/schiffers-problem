"""Rigorous ball-arithmetic check of the finite response matrix.

Input coordinates are exact integers divided by 2^48. NumPy/SciPy only
suggest the witnesses c0, B, R. Verification accepts them as exact dyadics
and recomputes all real and complex inequalities with FLINT (Arb/Acb).
The analytic estimates and Brouwer argument are in counterexample/one_wave_certificate.tex.
"""

import argparse
import csv
import time
from functools import cache
from hashlib import sha256
from math import factorial, isqrt
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, acb_poly, arb, ctx
from local_bounds import local_checks
from scipy import linalg, spatial, special


def ensure(test, message):
    if not test:
        raise ArithmeticError(message)


def upper(x):
    """A value for logging only. Every pass/fail test uses Arb comparison."""
    return float(x.upper())


def finite_witnesses(coords, order, lam, weights, passes):
    """Any fast numerical approximations will do if they pass verify()."""
    x = np.array(coords, dtype=float) / 2.0**48
    r = np.hypot(*x.T)
    angular = np.arctan2(x[:, 1], x[:, 0])
    n = np.arange(-order, order + 1)[:, None]
    distances = spatial.distance.pdist(x)
    M = spatial.distance.squareform(-special.j0(distances) - 1j * special.y0(distances))
    np.fill_diagonal(M, -1.0 + 1j * float(lam))
    W = special.hankel1(abs(n), r) * np.exp(-1j * n * angular)
    W *= np.asarray(list(map(float, weights)))[:, None]
    factor = linalg.lu_factor(M, overwrite_a=True)
    c = linalg.lu_solve(factor, np.exp(1j * x[:, 0]))
    B = linalg.lu_solve(factor, np.eye(len(x)))
    T = -1j * (W @ B) * c
    Q = np.vstack((T.real, T.imag))
    R = Q.T @ linalg.inv(Q @ Q.T)
    d = np.ones(len(x))
    for _ in range(passes):
        row = np.sum(abs(R), axis=1)
        d *= (row / row.max()) ** (-0.55)
        d /= d.max()
        R = (d[:, None] * Q.T) @ linalg.inv((Q * d) @ Q.T)
    return c, B, R


def H(x, n):
    return acb(x.bessel_j(n), x.bessel_y(n))


@cache
def taylor(j):
    """Taylor expansion H_0(a+l*u) through degree 23, a=j/16, l=1/2."""
    with ctx.workprec(416):
        a, length = arb(j) / 16, arb(1) / 2
        ensure(a >= 1, "Taylor center too small")
        co = [H(a, 0), -length * H(a, 1)]
        ensure(abs(co[0]) < 2 and abs(co[1]) < 2, "Hankel initial values")
        for n in range(22):
            previous = co[n - 1] if n else 0
            co.append(
                -(
                    length / a * (n + 1) ** 2 * co[n + 1]
                    + length**2 * co[n]
                    + length**3 / a * previous
                )
                / ((n + 1) * (n + 2))
            )
    return acb_poly(co)


def kernel(d, remainder):
    """Taylor acceleration. The grid index is checked again using Arb."""
    if not d > 1:
        return H(d, 0)
    j = round(float(d) * 16)
    u = 2 * d - arb(j) / 8
    ensure(abs(u) < arb("0.063"), "Taylor argument outside proved disk")
    return taylor(j)(u) + remainder


def direct_kernel(distance_squared):
    """Direct Arb enclosure for dyadic centers, with no Taylor acceleration."""
    with ctx.workprec(320):
        d = arb(distance_squared).sqrt() / 2**48
        return H(d, 0)


def exact_matrix(coords, order, lam, rmin, rmax, sep, weights, *, direct=False):
    size = len(coords)
    z = [acb(arb(x) / 2**48, arb(y) / 2**48) for x, y in coords]
    plane = acb_mat(size, 1, [(acb(0, 1) * u.real).exp() for u in z])
    W = acb_mat(2 * order + 1, size)
    for j, u in enumerate(z):
        with ctx.workprec(416):
            r = abs(u)
            ensure(rmin < r < rmax, f"Center radius {j}")
            angular = u.conjugate() / r
            h0, h1 = H(r, 0), H(r, 1)
            W[order, j] = h0 * weights[order]
            ph = acb(1)
            for m in range(1, order + 1):
                ph *= angular
                W[order + m, j] = h1 * ph * weights[order + m]
                W[order - m, j] = h1 * ph.conjugate() * weights[order - m]
                h0, h1 = h1, 2 * m / r * h1 - h0
    M = acb_mat(size, size)
    # Integer annular bins for a conservative bound on all |H_1| row sums.
    # Both input files have all radii below 52, so 16*d < 2*52*16.
    count = [[0] * (2 * 52 * 16) for _ in range(size)]
    if not direct:
        error = arb(0, "1e-27")
        ensure(2 * arb(".063") ** 24 / (1 - arb(".063")) < arb("1e-27"), "Taylor tail")
        remainder = acb(error, error)
    for j, u in enumerate(z):
        M[j, j] = acb(-1, lam)
        for i in range(j):
            d = abs(u - z[i])
            ensure(d > sep, f"Separation {i} and {j}")
            (x, y), (a, b) = coords[i], coords[j]
            distance_squared = (x - a) ** 2 + (y - b) ** 2
            value = direct_kernel(distance_squared) if direct else kernel(d, remainder)
            M[i, j] = M[j, i] = -value
            ix = isqrt(distance_squared) >> 44
            count[i][ix] += 1
            count[j][ix] += 1
    # Bound |H_0| by |H_1| at the same radius.
    bins = []
    with ctx.workprec(320):
        for l in range(len(count[0])):
            lo = max(arb(l) / 16, sep) - arb(".041")
            bins.append(abs(H(lo, 1)))
    largest = arb(0)
    for row in count:
        ensure(int(sum(row)) == size - 1, "Distance bin count")
        largest = largest.max(sum(mult * bins[l] for l, mult in enumerate(row) if mult))
    return M, W, plane, largest


def norm(A):
    """Upper bound for the absolute row-sum norm."""
    bound = arb(0)
    for i in range(A.nrows()):
        s = sum(abs(A[i, j]) for j in range(A.ncols()))
        bound = bound.max(s)
    return bound


def remove_identity(A):
    ensure(A.nrows() == A.ncols(), "Expected a square matrix")
    for i in range(A.nrows()):
        A[i, i] -= 1
    return A


def verify(n, threads, *, direct=False):
    """Run the existence test for one of two prescribed geometries."""
    order, alpha, lo, hi, digest = CASES[n]
    path = Path(__file__).with_name(f"centers_{n}.csv")
    ensure(
        sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == digest,
        "Center file changed",
    )
    passes = 3
    eta = "1e-8"
    start = time.monotonic()

    def log(*message):
        print(f"{time.monotonic() - start:6.1f}s", *message, flush=True)

    ctx.prec = 112
    ctx.threads = threads
    lam = 1 / arb(alpha)
    X = arb(lo) - arb(".001")
    # Row weights on the matching equations. Exact powers of two.
    with ctx.workprec(320):
        base = [abs(H(X, i)) for i in range(order + 2)]
    weights = []
    for j in range(-order, order + 1):
        w = arb(1)
        while not w * base[abs(j) + 1] < 1:
            w /= 2
        weights.append(w)
    log(f"{n} disks, order {order}, smallest weight", upper(min(weights)))
    with path.open(newline="") as f:
        rows = csv.reader(f)
        next(rows)
        coordinates = [tuple(map(int, row)) for row in rows]
    m = 2 * order + 1
    ensure(len(coordinates) == n, "Unexpected disk count")
    c0, B0, R0 = finite_witnesses(coordinates, order, lam, weights, passes)
    log("Suggested witnesses computed")
    if direct:
        log("Direct 320-bit Arb evaluation of", n * (n - 1) // 2, "disk pairs")
    M, W, plane, geom = exact_matrix(
        coordinates, order, lam, arb(lo), arb(hi) - arb(".001"), arb(".098"), weights,
        direct=direct,
    )
    log("Geometry and Helmholtz matrices enclosed. Max H1 row", upper(geom))
    c = acb_mat(n, 1, c0.tolist())
    B = acb_mat(B0.tolist())
    R = acb_mat(R0.tolist())
    # Form the complex norm representation from the two real blocks of R.
    Rc = acb_mat(n, m)
    for i in range(n):
        for j in range(m):
            ensure(R[i, j].imag == 0 and R[i, m + j].imag == 0, "Real controls")
            Rc[i, j] = R[i, j] - acb(0, 1) * R[i, m + j]
    del c0, B0, R0
    abs_c = [abs(c[j, 0]) for j in range(n)]
    outgoing = norm(c)
    h = W * c
    for j in range(m):
        h[j, 0] += weights[j] * (
            acb(0, 1) ** abs(j - order) - acb(0, 1) * int(j == order + 1)
        )
    err0, err1 = norm(M * c - plane), norm(h)
    log(
        "max |c|",
        upper(outgoing),
        "mass",
        upper(sum(abs_c)),
        "residuals",
        upper(err0),
        upper(err1),
    )
    A = W * B
    del W
    nB, nA, nRc = norm(B), norm(A), norm(Rc)
    log("B, A, Rc", *[upper(t) for t in (nB, nA, nRc)])
    nrh = norm(Rc * A)
    Kt = nRc + nrh
    log("Kt bound", upper(Kt))
    F = acb_mat(m, n)
    for i in range(m):
        for j in range(n):
            F[i, j] = -acb(0, 1) * A[i, j] * c[j, 0]
    res = F * R
    for i in range(m):
        res[i, i] -= 1
        res[i, m + i] -= acb(0, 1)
    delta = norm(res)
    log("Complex response error", upper(delta))
    del F, R, res
    err = norm(remove_identity(M * B))
    log("Monopole inverse error", upper(err))
    del M
    # Overwrite B with D=iB diag(c).
    for i in range(n):
        for j in range(n):
            B[i, j] *= acb(0, 1) * c[j, 0]
    DR = B * Rc
    DC = B * Rc.conjugate()
    del B
    Kz = nB + (norm(DR) + norm(DC) + norm(DR * A) + norm(DC * A.conjugate())) / 2
    log("Kz bound", upper(Kz))
    del A, DR, DC, Rc
    # Check invariance of the two finite-dimensional balls and density ball.
    radius = arb(eta)
    defect = err * (1 + outgoing * Kt) + delta * (1 + nA)
    dz, dl = radius * Kz, radius * Kt
    log("defect, dz, dl", upper(defect), upper(dz), upper(dl))
    C = outgoing + dz
    mass = sum(abs_c) + n * dz
    # Enclose allowed disk radii by monotonicity of -Y0/J0.
    t = 2 * (-arb.const_euler() - arb.pi() * (lam - dl) / 2).exp() * arb("1.001")
    ensure(
        lam > dl
        and 0 < t < arb("1e-6")
        and -t.bessel_y(0) < (lam - dl) * t.bessel_j(0),
        "Disk radii",
    )
    # Explicit majorants for the nonconstant disk densities
    q = t / arb(".04")
    G = 2 + C * geom
    density = 4 * t * G
    small = t * density * geom
    global_error = n * t * density
    verify_pressure = 1 + C * geom + 1 + small
    force = (
        arb("3.15") * t * (1 + C * geom + arb("51") * (arb("1e-8") + small))
        + 7 * verify_pressure * 2 * q**2 / (1 - q) ** 2
    )
    ensure(force < density, "High disk modes")
    log(
        "t, density, site and central defects",
        upper(t),
        upper(density),
        upper(small),
        upper(global_error),
    )
    # Weighted high-mode tail on the central annuli
    x = arb("13.36")
    scale = arb("50.3")
    k = order + 1
    first = (x / 2) ** k / factorial(k)
    with ctx.workprec(384):
        vk = first * abs(H(X, k))
        v1 = first * x / (2 * (k + 1)) * abs(H(X, k + 1))
    ratio = arb(".8")
    ensure(
        x / (X * ratio) + x**2 / (4 * (k + 1) * (k + 2) * ratio**2) < 1
        and v1 < ratio * vk,
        "Hankel tail",
    )
    ensure(x / (2 * (k + 1)) < 1, "Bessel tail")
    amp = (
        2
        * arb(".272")
        * (scale / (4 * (k + 1))).exp()
        * (first / (1 - x / (2 * (k + 1))) + (mass + n * density) * vk / (1 - ratio))
    )
    wc = 337 * amp
    ensure(0 < amp < arb("1e-12") and wc < arb("1e-8"), "Local open set")
    log("Incident error and outgoing bound", upper(amp), upper(wc))
    first_res = defect * radius + err0 + dz * dl + small + wc
    second_res = defect * radius + err1 + global_error
    log("Brouwer balls", upper(first_res), upper(second_res), "radius", upper(radius))
    ensure(first_res < radius and second_res < radius, "Coupled residual")
    # Outward-rounded summary in the paper. These checks never use upper(),
    # which converts to floating point solely for console output.
    observations = (
        geom,
        err0,
        err1,
        Kt,
        Kz,
        defect,
        t,
        density,
        amp,
        first_res,
        second_res,
    )
    for value, cap in zip(observations, TABLE[n], strict=True):
        ensure(value < arb(cap), f"Paper table bound {cap}")
    log("All matrix, residual and table checks passed")


TABLE = {
    500: (
        "92",
        "3e-14",
        "3e-14",
        "7500",
        "87",
        "1e-6",
        "7.5e-8",
        "8.5e-6",
        "1.2e-15",
        "1.3e-10",
        "3.2e-10",
    ),
    1790: (
        "414",
        "3e-14",
        "3e-14",
        "82000",
        "585",
        "5e-5",
        "6.9e-9",
        "2.6e-6",
        "1.1e-14",
        "4.9e-9",
        "3.2e-11",
    ),
}


# The order is the last MATCHED angular order, not the first omitted.
CASES = {
    500: (
        44,
        ".095",
        "34",
        "52",
        "00c23cf9621e8fccd7bb742347f60c92834a8199bc106c04cf628bedc3af44c3",
    ),
    1790: (
        48,
        ".083",
        "28.49",
        "40",
        "281fc1a9b427c5b22a8471e498633bfa14415b508d9cf39d8b1a97343435e1a0",
    ),
}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "case", choices=["500", "1790", "all"], nargs="?", default="500"
    )
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument(
        "--direct", action="store_true",
        help="recompute each pair interaction directly at 320 bits (slower)",
    )
    args = parser.parse_args()
    ensure(args.threads >= 1, "Use a positive number of threads")
    local_checks()
    for n in CASES if args.case == "all" else [int(args.case)]:
        verify(n, args.threads, direct=args.direct)
