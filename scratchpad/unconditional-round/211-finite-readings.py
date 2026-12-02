"""Finite measured Fourier coefficients certifying a singleton across a disk resonance."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
post = import_module("185-resonant-enclosure")
trace = import_module("162-trace")


def trace_norm_bound(a, b, band, n, z, distance):
    """High-order trace of the difference, using only the known low-order trace."""
    # Check the reporting Robin spectrum and coefficient estimates in (1) of 185.
    post.trace_bound(a, b, band, n, n + 1, z, use_ratio=True)
    beta = F(band, 2)
    mu_factor = z**2 / (z**2 - b**2)
    rho = a / b
    gap = 1 - rho**2
    h = (1 + beta * (b - a) / a) * post.up(
        4 * rho**(2 * n) * ((n + 1) / gap + rho**2 / gap**2)
    )
    ell = 1 + h / post.down(beta)
    delta = b / ((2 * n / b - 1) * post.weight(n + 1, band))
    loss = ell * mu_factor * delta
    assert loss < 1
    p = post.up(beta + 2 * b)
    disk = post.up(beta + 2 * a)
    # Both S and the interior physical field are allowed to be large.
    # The low trace of the true total differs from the low reference trace by distance.
    low = p + disk + distance
    monopole = 2 + distance / post.down(beta)
    force = p + b / post.down(beta)
    rim = trace.bessel_rows(b, 1)
    assert b**2 * trace.abs2_bounds(rim[1])[1] < 16 * trace.abs2_bounds(rim[0])[0]
    kappa = (beta + 4) / beta
    high_total = (ell * mu_factor * (force + kappa * low) + h * monopole) / (1 - loss)
    return high_total + p + disk


def error(a, b, band, n, z, r, m, distance):
    """Supremum on all radii >=r; distances use wavenumber-one coordinates."""
    assert a < b < r <= 4 and m >= n
    assert m >= max(n, 11) and band <= m + 1
    assert trace.bessel_rows(r, 1)[1][0][0] > 0
    rim = trace.bessel_rows(b, 10)
    outer = trace.bessel_rows(r, 10)
    ratio2 = [trace.abs2_bounds(o)[1] / trace.abs2_bounds(i)[0] for i, o in zip(rim, outer)]
    low2 = sum((1 + (l > 0)) * ratio2[l] / post.weight(l, band) for l in range(11))
    q = b / r
    # x (log |H_l(x)|)' <= 1-l on b <= x <= r <= 4 for l >= 11.
    low2 += 2 * q**20 / (post.weight(11, band) * (1 - q*q))
    high2 = 2 * q**(2*m) / (post.weight(m + 1, band) * (1 - q*q))
    tail_norm = trace_norm_bound(a, b, band, n, z, distance)
    return distance * post.up(low2) + post.up(high2) * tail_norm


CASES = [
    # native size, reference disk, rim, band, split, Robin test, measured order, field margin
    ("3", 3.0, "3.0687", 40, 39, "3.6446", 42, 32),
    ("3.5", 3.5, "3.5232", 142, 141, "3.7778", 145, 128),
    ("3.75", 3.75, "3.7582", 403, 806, "3.8127", 820, 512),
    ("3.8", 3.796875, "3.802", 1343, 2686, "3.826", 2730, 2048),
]


def certify(case):
    a, ref, b, band, n, z, m, denominator = case
    guard = F(245, 64)
    margin = F(1, denominator)
    distance = margin / 3
    assert F(ref) <= F(a)
    rows = trace.bessel_rows(F(ref), 4)
    echo_squared = F(0)
    for order, row in enumerate(rows):
        j_lo, j_hi = row[0]
        j_abs_lo = max(F(0), j_lo, -j_hi)
        echo_squared += (1 + (order > 0)) * j_abs_lo**2 / trace.abs2_bounds(row)[1]
    assert echo_squared > 1
    e = error(F(a), F(b), band, n, F(z), guard, m, distance)
    assert e < margin, (a, float(e), float(margin))
    disk = import_module("167-disk-fill")
    boxes = disk.exterior_margin(ref, float(guard), 64.0, float(margin))
    print(f"kR <= {a}, reference {ref}, orders |n| <= {m}, distance <= {distance}, "
          f"error <= {float(e):.9g} (rounded), reference margin > {margin}, {boxes} boxes.", flush=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", choices=[c[0] for c in CASES])
    args = parser.parse_args()
    trace.verify_constants()
    for case in CASES:
        if args.size is None or args.size == case[0]:
            certify(case)
