"""Give rigorous lower bounds on the number of modes a proposed enclosure contains."""

from argparse import ArgumentParser
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("197-radius")
double = import_module("196-beveled-list")
TICKS = 1 << 20


def mesh(facets, ellipse, sectors, layers):
    """Rational homothetic rings within the convex enclosure, counterclockwise."""
    assert layers >= 2 and sectors >= 1
    rim = []
    for i in range(4 * sectors):
        quadrant, j = divmod(i, sectors)
        x, y = sectors - j, j
        for _ in range(quadrant):
            x, y = -y, x
        # Parametrize the ray by an integer multiplier in units of TICKS.
        upper = min(
            F(c) * TICKS / (F(a) * x + F(b) * y)
            for a, b, c in facets
            if F(a) * x + F(b) * y > 0
        )
        end = int(upper)
        if ellipse:
            center, major, minor = ellipse

            def inside(t):
                return ((F(t * x, TICKS) - center) / major) ** 2 + (
                    F(t * y, TICKS) / minor
                ) ** 2 <= 1

            lo, hi = 0, end + 1
            assert inside(lo)
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if inside(mid):
                    lo = mid
                else:
                    hi = mid
            end = lo
        assert end > 0
        rim.append((end * x, end * y))
    return mesh_from_rim(rim, layers)


def mesh_from_rim(rim, layers):
    """Triangulate rational radial sectors using concentric homothetic rings."""
    # Coordinates now have denominator TICKS*layers. Every triangle joins consecutive rays.
    points = [(0, 0)]
    for k in range(1, layers + 1):
        points.extend((k * x, k * y) for x, y in rim)
    faces = []
    count = len(rim)
    for j in range(count):
        nxt = (j + 1) % count
        faces.append((0, 1 + j, 1 + nxt))
        for k in range(1, layers):
            inner = 1 + (k - 1) * count
            outer = inner + count
            faces.append((inner + j, outer + j, outer + nxt))
            faces.append((inner + j, outer + nxt, inner + nxt))
    return points, faces, len(points) - count, TICKS * layers


def local_data(points, faces):
    for face in faces:
        p, q, r = (points[i] for i in face)
        cross = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        assert cross > 0
        gx = (q[1] - r[1], r[1] - p[1], p[1] - q[1])
        gy = (r[0] - q[0], p[0] - r[0], q[0] - p[0])
        yield face, cross, gx, gy


def choose_trials(local, interior, denom, number):
    rows, cols, stiffness, mass = [], [], [], []
    for face, area2, gx, gy in local:
        for a, i in enumerate(face):
            if i >= interior:
                continue
            for b, j in enumerate(face):
                if j < interior:
                    rows.append(i)
                    cols.append(j)
                    stiffness.append((gx[a] * gx[b] + gy[a] * gy[b]) / (2 * area2))
                    mass.append(area2 * (1 + int(i == j)) / (24 * denom**2))

    def sparse(values):
        return coo_matrix((values, (rows, cols)), shape=(interior, interior)).tocsc()

    values, vectors = eigsh(
        sparse(stiffness),
        k=number,
        M=sparse(mass),
        sigma=0,
        which="LM",
        v0=np.linspace(0.5, 1.5, interior),
    )
    print("Trial quotients from floating-point selection:", values, flush=True)
    return np.rint(vectors * (1 << 24)).astype(np.int64).tolist()


def verify(local, values, number, denom, threshold):
    # Bound the integer-scaled stiffness minus mass matrix entry by entry.
    lower = [[0] * number for _ in range(number)]
    upper = [[0] * number for _ in range(number)]
    for face, area2, gx, gy in local:
        uv = [values[i] if i < len(values) else [0] * number for i in face]
        dx, dy, total = (
            [sum(weights[t] * uv[t][j] for t in range(3)) for j in range(number)]
            for weights in (gx, gy, (1, 1, 1))
        )
        for j in range(number):
            for i in range(j + 1):
                kinetic = (
                    12
                    * denom**2
                    * threshold.denominator
                    * (dx[i] * dx[j] + dy[i] * dy[j])
                )
                mass = (
                    threshold.numerator
                    * area2
                    * (total[i] * total[j] + sum(u[i] * u[j] for u in uv))
                )
                lower[i][j] += kinetic // area2 - mass
                upper[i][j] += -((-kinetic) // area2) - mass
    for i in range(number):
        row = [(min(i, j), max(i, j)) for j in range(number) if i != j]
        off = sum(max(abs(lower[a][b]), abs(upper[a][b])) for a, b in row)
        assert upper[i][i] + off < 0, (
            "trial space did not certify the requested dimension"
        )


def certify(case, sectors=32, layers=32):
    ellipse = None
    if case == "ellipse":
        # Candidate intersection at kR=2.18, with experimentally relaxed supports.
        rows = [(F(a), F(b), F(c) + F(7, 200)) for a, b, c in previous.FACETS]
        ellipse = F(9, 10), F(28, 5), F(183, 50)
        number, threshold = 3, F(987, 1000)
    else:
        rows = [double.FACETS[i] for i in double.FINAL]
        newest = import_module("206-contact-cones").FACETS
        outer_caps = {(F(a), F(b)): F(c) for a, b, c in newest}
        assert {(F(a), F(b)) for a, b, _ in rows} == set(outer_caps)
        assert all(F(c) <= outer_caps[F(a), F(b)] for a, b, c in rows)
        number, threshold = 5, F(173, 200)
    facets = rows + [(a, -b, c) for a, b, c in rows if b]
    points, faces, interior, denom = mesh(facets, ellipse, sectors, layers)
    terms = list(local_data(points, faces))
    values = choose_trials(terms, interior, denom, number)
    verify(terms, values, number, denom, threshold)
    print(
        f"Certified {number} independent trials with quotient strictly below {threshold} "
        f"on {len(faces)} inscribed triangles."
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("ellipse", "polygon"))
    parser.add_argument("--sectors", type=int, default=32)
    parser.add_argument("--layers", type=int, default=32)
    args = parser.parse_args()
    assert args.layers >= 2 and args.sectors >= 4
    certify(args.case, args.sectors, args.layers)
