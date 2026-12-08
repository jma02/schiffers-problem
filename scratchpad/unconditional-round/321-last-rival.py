"""Certify a one-wave missing-area criterion on the radius-2.367 disk band."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import soft_disk_cert as disk
from soft_disk_cert_ia import Iv, PI, dn

sys.path.insert(0, str(HERE))
enclosure = import_module("231-list-two")

# Every parameter grid and box midpoint below is dyadic.
Z_LO = 294 / 128
Z_HI = 303 / 128
RADIAL_STEP = 1 / 16
ANGLE_COUNT = 64
LAST_S = 7
MATERIAL_DEFICIT = F(1, 100)
CONORMAL = 2.25


def conormal_bound():
    # At the surface ur is the centered derivative. Mst and Msz control
    # changes of angle and of disk radius at fixed zero standoff.
    th = disk.THMAX / 512
    a, t = np.meshgrid(np.arange(Z_LO + 1 / 1024, Z_HI, 1 / 512),
                       (np.arange(512) + 0.5) * th)
    a, t = a.ravel(), t.ravel()
    za, ht = np.full_like(a, 1 / 1024), np.full_like(t, th / 2)
    zero = np.zeros_like(a)
    out = disk.eval_boxes(a, za, zero, zero, t, ht, debug=True)
    tail = disk.U(4 * disk.tJ(disk.U(a + za), disk.N + 1)
                  * (1 + (disk.N + 1) / disk.D(a - za)))
    bound = disk.U(out["ur"].absup() + out["Mst"] * ht + out["Msz"] * za + tail)
    assert np.max(bound) < CONORMAL
    return float(np.max(bound))


def trace_factor():
    # In unit-wavenumber variables d bounds M/E for functions supported on
    # the missing material. j_01 > 2.4 follows from the alternating series.
    a = Iv(Z_LO, Z_HI)
    j = Iv(12) / 5
    y = (j / 2).sqr()
    term, base = Iv(1), Iv(1)
    for n in range(1, 8):
        term = -term * y / (n * n)
        base = base + term
    assert base.lo > 0 and (1 - y / 2).lo > 0  # J_1 positive up to 2.4
    fraction = Iv(MATERIAL_DEFICIT.numerator) / MATERIAL_DEFICIT.denominator
    missing = fraction * PI * a.sqr()
    d = 8 * missing / (PI * j.sqr() * (1 - 2 * fraction))
    assert d.hi < 1
    t = missing * (1 + 2 * d.sqrt() / a).sqr() / (1 - d)
    return (t * CONORMAL / (2 * PI * a)).hi, missing.hi


def outgoing_kernel(s_lo):
    """Upper bound for sum_n |H_n(a+s)/H_n(a)| at s >= s_lo."""
    order = disk.N
    numerator = Iv(disk.habs(Z_LO + s_lo, lower=False))
    denominator = Iv(disk.habs(np.array([Z_HI]), lower=True))
    ratios = numerator / denominator
    # Use monotonicity in radius first, then order recurrence for the
    # fixed pair (Z_HI,Z_LO+s_lo). All tested s_lo exceed Z_HI-Z_LO.
    step = (Iv(2 * order) / (Iv(Z_LO) + Iv(s_lo)) + 1) / (Iv(2 * order) / Z_HI - 1)
    assert np.all(step.hi < 1)
    total = ratios[0] + 2 * ratios[order] * step / (1 - step)
    for n in range(1, order + 1):
        total = total + 2 * ratios[n]
    return total.hi


def check():
    assert Z_LO < F(23006, 10000) and Z_HI > F(2367, 1000)
    facets = enclosure.previous.base.reflected(enclosure.FACETS)
    vertices = enclosure.spectrum.fitted.polygon_vertices(facets)
    assert all(x*x + y*y < 81 for x, y in vertices) and Z_LO + LAST_S > 9
    q = conormal_bound()
    factor, missing = trace_factor()
    theta_step = disk.THMAX / ANGLE_COUNT
    # On each angular strip, protect every standoff beyond the final cell
    # that fails the rigorous pressure comparison for some disk radius.
    edges = np.arange(1 / 2, LAST_S, RADIAL_STEP)
    errors = disk.U(factor * outgoing_kernel(edges))
    z, rad, angle = np.meshgrid(
        np.arange(Z_LO + 1 / 256, Z_HI, 1 / 128), np.arange(len(edges)),
        np.arange(ANGLE_COUNT), indexing="ij")
    z, rad, angle = z.ravel(), rad.ravel(), angle.ravel()
    frontier = np.full(ANGLE_COUNT, 0.5)
    block = 4096
    for start in range(0, len(z), block):
        sl = slice(start, start + block)
        a, j, i = z[sl], rad[sl], angle[sl]
        s = edges[j] + RADIAL_STEP / 2
        t = (i + 0.5) * theta_step
        _, _, margin, _, _, _ = disk.eval_boxes(
            a, np.full_like(a, 1 / 256), s, np.full_like(s, RADIAL_STEP / 2),
            t, np.full_like(t, theta_step / 2), force_value=True)
        bad = dn(margin) <= errors[j]
        np.maximum.at(frontier, i[bad], edges[j[bad]] + RADIAL_STEP)
    # The integral over both reflected wedges cancels the polar factor 1/2.
    area = sum(F(theta_step) * (2 * F(Z_HI) * F(s) + F(s)**2) for s in frontier)
    two_signs = 2 * F(31415, 10000) * F(12, 5)**2
    print(f"conormal <= {q:.6f}, normalized trace factor <= {factor:.6f}", flush=True)
    print(f"{len(z)} pressure test boxes; exterior area <= {area} ({float(area):.8f})", flush=True)
    assert area < F(33185, 1000) and F(float(missing)) < F(177, 1000)
    assert area + F(float(missing)) < two_signs
    return area


if __name__ == "__main__":
    check()
