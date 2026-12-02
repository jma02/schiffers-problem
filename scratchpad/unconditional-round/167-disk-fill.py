"""Certify rim propagation and an exterior pressure margin for the disk ka=3."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import soft_disk_cert as disk
from soft_disk_cert_ia import Iv, dn, up


def rim_constants(a, guard):
    n = disk.N
    ha = disk.habs(np.array([a]), lower=True)[:, 0]
    hg = disk.habs(np.array([guard]), lower=False)[:, 0]
    inv = Iv(1) / Iv(ha)
    ratio = Iv(hg) * inv
    next_inv = Iv(1) / (Iv(2 * n) / a - 1)
    next_ratio = (Iv(2 * n) / guard + 1) * next_inv
    assert next_ratio.hi < 1
    total_inv, total_ratio = Iv(0), Iv(0)
    for j in range(n + 1):
        mult = 1 if j == 0 else 2
        total_inv = total_inv + mult * inv[j]
        total_ratio = total_ratio + mult * ratio[j]
    total_inv = total_inv + 2 * inv[n] * next_inv / (1 - next_inv)
    total_ratio = total_ratio + 2 * ratio[n] * next_ratio / (1 - next_ratio)
    product = total_inv * total_ratio / (disk.PI * a).sqr()
    assert product.hi < (Iv(231) / 100).lo
    return float(product.hi)


def exterior_margin(a=3.0, guard=3.75, far=32.0, threshold=1 / 32):
    """Certify exterior pressure above a dyadic threshold for this centered disk."""
    assert 0 < a < guard < far and 0 < threshold < 1
    # For all r >= far the scattered modulus is bounded by the same number.
    assert disk.far_bound(a, a, np.array([far]))[0] < dn(1 - threshold)
    # All angle/radius endpoints, midpoints and bisections are dyadic.
    se = np.linspace(guard - a, far - a, 17)
    te = np.linspace(0.0, disk.THMAX, 33)
    sc, tc = np.meshgrid((se[1:] + se[:-1]) / 2, (te[1:] + te[:-1]) / 2)
    sc, tc = sc.ravel(), tc.ravel()
    hs = np.full_like(sc, (se[1] - se[0]) / 2)
    ht = np.full_like(tc, (te[1] - te[0]) / 2)
    count = 0
    for _ in range(40):
        _, parts, margin, _, _, _ = disk.eval_boxes(
            np.full_like(sc, a),
            np.zeros_like(sc),
            sc,
            hs,
            tc,
            ht,
            force_value=True,
        )
        count += len(sc)
        keep = ~(dn(margin) > threshold)
        if not keep.any():
            return count
        sc, hs, tc, ht = (x[keep] for x in (sc, hs, tc, ht))
        radial = parts[0, keep] >= parts[1, keep]
        hs = np.where(radial, hs / 2, hs)
        ht = np.where(radial, ht, ht / 2)
        sc = np.concatenate((sc - radial * hs, sc + radial * hs))
        tc = np.concatenate((tc - ~radial * ht, tc + ~radial * ht))
        hs = np.tile(hs, 2)
        ht = np.tile(ht, 2)
        assert len(sc) < 200000
    raise AssertionError("Uncertified boxes remain")


if __name__ == "__main__":
    value = rim_constants(3.0, 3.75)
    count = exterior_margin()
    # J_0 is decreasing up to 9/4 by the two-term lower bound for J_1.
    y = (Iv(9) / 8).sqr()
    assert (1 - y + y.sqr() / 4 - y.sqr() * y / 36).lo > 0
    # pi > 3, j_0,1 > 9/4 give 17/(pi*j_0,1**2) < 9/8.
    m = Iv(1) / 100
    K = Iv(9) / 8
    D = 3 * K * m / (1 - 32 * K * m / 9)
    error = Iv(231) / 100 * m * (1 + 2 * D.sqrt() / 3).sqr() / (1 - D)
    assert error.hi < 1 / 32
    print(f"Disk pressure > 1/32 outside r=15/4 ({count} polar boxes).")
    print(f"Propagation times conormal constant < {up(value):.8f}.")
    print(f"Pressure error <= {up(error.hi):.9f} < 1/32.")
