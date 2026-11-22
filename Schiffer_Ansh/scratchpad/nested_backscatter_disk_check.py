"""Verify a degree-three backscatter jet cone at kR=16 and sample larger disks."""

import ctypes
import ctypes.util
import math
import os
from fractions import Fraction

import numpy as np

from hard_disk_stationary_node_certificate import bessel_at
from hard_shell_annulus_certificate import Box


def certify_disk():
    radius, cutoff = 16, 64
    # cos(theta)=(t²-1)/(t²+1), sin(theta)=2t/(t²+1), t listed in thousandths.
    spot_parameters = [-509, -559, -457, -96, -209, -284, 96, 209, 284, 509, 404, 457]
    js, ys = bessel_at(Box(radius), cutoff + 1)
    m = cutoff + 1
    assert ys[m].hi < ys[m-1].lo < -1
    tail_ratio = Fraction(m+1, m)**3 / (Fraction(2*m, radius)-1)
    tail = 2 * Fraction(m, radius)**3 / Fraction(float(-ys[m].hi)) / (1-tail_ratio)
    assert 0 < tail_ratio < 1 and tail < Fraction(1, 10**12)
    t = Box(spot_parameters) / 1000
    cosine, sine = (t.square()-1)/(1+t.square()), 2*t/(1+t.square())
    c, s = Box(1), Box(0)
    derivatives = [(Box(0), Box(0)) for _ in range(4)]
    for order in range(cutoff + 1):
        norm = js[order].square() + ys[order].square()
        assert norm.lo > 0
        real, imag = js[order] / norm, -ys[order] / norm
        real, imag = ((real, imag), (-imag, real),
                      (-real, -imag), (imag, -real))[order % 4]
        for degree in range(4):
            # The omitted common conormal factor -2i/(pi R) preserves the cone.
            factor = (2 if order else 1) * (order / radius)**degree
            angular = (c, s, -c, -s)[degree]
            old_real, old_imag = derivatives[degree]
            derivatives[degree] = (old_real + factor*angular*real,
                                   old_imag + factor*angular*imag)
        c, s = c*cosine-s*sine, s*cosine+c*sine
    derivatives = [(a.widen(1e-12), b.widen(1e-12)) for a, b in derivatives]
    real, imag = derivatives[0]
    rows = [real*a-imag*b for a, b in derivatives]
    rows.extend(real*b+imag*a for a, b in derivatives)
    mid = np.stack([(row.lo+row.hi)/2 for row in rows])
    candidate_inverse = np.linalg.pinv(mid)
    candidate_weights = np.ones(mid.shape[1]) - candidate_inverse @ mid.sum(axis=1)
    # The NumPy outputs are only proposals. Certify I-AB and Aw using interval
    # scalar products, treating the proposed floating-point entries as exact.
    max_inverse_error = 0.0
    max_residual = 0.0
    for row_index, row in enumerate(rows):
        errors = Box(0)
        for column_index, column in enumerate(candidate_inverse.T):
            product = sum((row[j]*column[j] for j in range(len(column))), Box(0))
            error = (1 if row_index == column_index else 0) - product
            errors += Box(max(abs(error.lo), abs(error.hi)))
        max_inverse_error = max(max_inverse_error, float(errors.hi))
        residual = sum((row[j]*candidate_weights[j] for j in range(len(candidate_weights))),
                       Box(0))
        max_residual = max(max_residual, float(max(abs(residual.lo), abs(residual.hi))))
    inverse_norm = max(float(sum((Box(abs(x)) for x in line), Box(0)).hi)
                       for line in candidate_inverse)
    assert max_inverse_error < 1
    correction = Box(inverse_norm)*max_residual/(1-Box(max_inverse_error))
    positive_lower = (Box(min(candidate_weights))-correction).lo
    assert positive_lower > 0
    print(f"kR=16 certificate: ||I-AB||inf <= {max_inverse_error:.6g}, "
          f"||Aw||inf <= {max_residual:.6g}, exact weights >= {positive_lower:.6g}")

def bessel_functions():
    library = ctypes.CDLL("ucrtbase" if os.name == "nt" else ctypes.util.find_library("m"))
    prefix = "_" if os.name == "nt" else ""
    functions = [getattr(library, prefix + name) for name in ("jn", "yn")]
    for function in functions:
        function.argtypes = (ctypes.c_int, ctypes.c_double)
        function.restype = ctypes.c_double
    return functions


def cone_matrix(radius, cutoff, transverse_nodes):
    bessel_j, bessel_y = bessel_functions()
    orders = np.arange(-cutoff, cutoff + 1)
    positive_hankel = np.array(
        [complex(bessel_j(i, radius), bessel_y(i, radius)) for i in range(cutoff + 1)]
    )
    parity = np.where((orders < 0) & (orders % 2 == 1), -1.0, 1.0)
    conormal_modes = (
        -2j / (math.pi * radius) * (1j ** (orders % 4))
        / (parity * positive_hankel[abs(orders)])
    )
    columns = []
    for transverse in transverse_nodes:
        nominal_axial = -math.sqrt(1 - transverse**2)
        for phase in (0, 2 * math.pi / 3, 4 * math.pi / 3):
            winding = round((2 * radius * nominal_axial - phase) / (2 * math.pi))
            axial = (2 * math.pi * winding + phase) / (2 * radius)
            angle = math.copysign(math.acos(axial), transverse)
            modes_at_spot = conormal_modes * np.exp(1j * orders * angle)
            conormal = np.sum(modes_at_spot)
            jet = np.array(
                [conormal * np.sum(modes_at_spot * (-1j * orders / radius) ** degree)
                 for degree in range(len(transverse_nodes))]
            )
            columns.append(np.concatenate((jet.real, jet.imag)))
    return np.stack(columns, axis=1)


def main():
    certify_disk()
    nodes = (-0.83, -0.42, 0.32, 0.76)
    print("radius  min_singular  min_weight  null_residual  extra_mode_change")
    for radius in (40.0, 80.0, 160.0):
        cutoff = math.ceil(radius + 12 * radius ** (1 / 3) + 12)
        matrix = cone_matrix(radius, cutoff, nodes)
        refined = cone_matrix(radius, cutoff + 15, nodes)
        left_inverse = np.linalg.pinv(matrix)
        weights = np.ones(matrix.shape[1]) - left_inverse @ matrix.sum(axis=1)
        singular = np.linalg.svd(matrix, compute_uv=False)
        print(f"{radius:6.0f}  {singular[-1]:12.5g}  {min(weights):10.5g}  "
              f"{np.max(np.abs(matrix @ weights)):13.4g}  "
              f"{np.max(abs(matrix-refined)):17.4g}")


if __name__ == "__main__":
    main()
