"""Reconstruct a deterministic three-dimensional monopole list from angular jets."""

import math
import numpy as np


def angular_jet(positions, masses, k):
    z = positions[:, 0] + 1j * positions[:, 1]
    h = positions[:, 2]
    b = masses * np.exp(-1j * k * h)
    lam = -1j * k * z
    count = len(masses)
    m = np.array([np.sum(b * lam**q) for q in range(2 * count)])
    mixed = []
    for q in range(1, count + 1):
        gradient = np.conj(z) * lam**q - 2 * q * h * lam ** (q - 1)
        if q >= 2:
            gradient -= q * (q - 1) * z * lam ** (q - 2)
        mixed.append(-1j * k * np.sum(b * gradient))
    return m, np.array(mixed)


def retrieve(m, mixed, k):
    count = len(mixed)
    hankel = np.array([m[row : row + count] for row in range(count)])
    coeff = np.linalg.solve(hankel, -m[count : 2 * count])
    lam = np.roots(np.r_[1, coeff[::-1]])
    matrix = np.vander(lam, N=count, increasing=True).T
    b = np.linalg.solve(matrix, m[:count])
    z = lam / (-1j * k)
    axial = []
    for q in range(1, count + 1):
        value = np.sum(b * np.conj(z) * lam**q) - mixed[q - 1] / (-1j * k)
        if q >= 2:
            value -= q * (q - 1) * np.sum(b * z * lam ** (q - 2))
        axial.append(value / (2 * q))
    h = np.linalg.solve(matrix, axial) / b
    assert max(abs(h.imag)) < 1e-10
    xyz = np.stack((z.real, z.imag, h.real), axis=1)
    masses = b * np.exp(1j * k * h.real)
    assert max(abs(masses.imag)) < 1e-10
    order = np.argsort(xyz[:, 0])
    return xyz[order], masses.real[order]



def q_by_depth(m, z, k):
    """Polynomial in t multiplying each h^v in the exact mth s derivative."""
    polynomial = np.polynomial.Polynomial
    t = polynomial([0, 1])
    if m == 0:
        return [polynomial([1])]
    parts = [polynomial([0j]) for _ in range(m + 1)]
    for ell in range(1, m + 1):
        scalar = math.factorial(m) * (-1j * k)**ell / math.factorial(ell)
        factor = scalar * math.comb(m - 1, ell - 1) * (-t)**(m - ell)
        for v in range(ell + 1):
            parts[v] += (
                factor * math.comb(ell, v) * (-2 * t)**v
                * (np.conj(z) - z * t**2)**(ell - v)
            )
    return parts


def exponential_series(lam, order):
    return np.polynomial.Polynomial([lam**n / math.factorial(n) for n in range(order + 1)])


def raw_mixed_jet(positions, masses, k, cap):
    total_order = 4 * cap - 2
    rows = []
    for m in range(2 * cap):
        total = np.polynomial.Polynomial([0j])
        for (x, y, h), mass in zip(positions, masses):
            z = complex(x, y)
            b = mass * np.exp(-1j * k * h)
            q = sum((part * h**v for v, part in enumerate(q_by_depth(m, z, k))), 0)
            total += b * exponential_series(-1j * k * z, total_order - m) * q
        rows.append(total.truncate(total_order - m + 1))
    return rows


def prony_with_cap(moments, cap, tolerance=1e-7):
    hankel = np.array([moments[row : row + cap] for row in range(cap)])
    size = int(np.linalg.matrix_rank(hankel, tol=tolerance))
    if size == 0:
        return [], []
    c = np.linalg.solve(hankel[:size, :size], -moments[size : 2 * size])
    nodes = np.roots(np.r_[1, c[::-1]])
    weights = np.linalg.solve(np.vander(nodes, N=size, increasing=True).T, moments[:size])
    return nodes, weights


def staged_recovery(jet, cap, k):
    known = []
    grouped = []
    m = 0
    while m < cap or m <= 2 * (cap - len(known) + 1) - 1:
        if m >= cap and not known:
            return []
        residual = jet[m]
        for z, depth_moments in zip(known, grouped):
            partials = q_by_depth(m, z, k)
            lower = sum((partials[v] * value for v, value in enumerate(depth_moments)), 0)
            residual -= exponential_series(-1j * k * z, 4 * cap - 2 - m) * lower
        coeff = np.pad(residual.coef, (0, 6 * cap))
        max_order = 2 * cap - 1 if m < cap else len(known) - 1
        moments = np.array([
            math.factorial(u) * coeff[m + u] / (2j * k)**m
            for u in range(max_order + 1)
        ])
        if m < cap:
            nodes, values = prony_with_cap(moments, cap)
            for seq in grouped:
                seq.append(0j)
            for node, value in zip(nodes, values):
                z = node / (-1j * k)
                match = next((i for i, old in enumerate(known) if abs(z - old) < 1e-6), None)
                if match is None:
                    known.append(z)
                    grouped.append([0j] * m + [value])
                else:
                    grouped[match][-1] = value
        else:
            nodes = -1j * k * np.array(known)
            values = np.linalg.solve(np.vander(nodes, N=len(nodes), increasing=True).T, moments)
            for seq, value in zip(grouped, values):
                seq.append(value)
        m += 1

    result = []
    depth_cap = cap - len(known) + 1
    for z, depth_moments in zip(known, grouped):
        depths, values = prony_with_cap(np.array(depth_moments), depth_cap)
        for h, value in zip(depths, values):
            result.append(np.array([z.real, z.imag, h.real, (value * np.exp(1j * k * h)).real]))
    return result


def fixed_axis_collision_test():
    k = 1.0
    cap = 4
    xyz = np.array([
        [0.0, 0.0, 0.0], [0.0, 0.0, math.pi], [0.0, 0.0, 2 * math.pi], [0.9, -0.5, 0.2]
    ])
    masses = np.array([1.0, 2.0, 1.0, 0.6])
    raw = raw_mixed_jet(xyz, masses, k, cap)
    out = staged_recovery(raw, cap, k)
    assert len(out) == cap
    expected = np.column_stack([xyz, masses])
    discrepancy = max(min(np.max(np.abs(item - ref)) for item in out) for ref in expected)
    print("staged fixed-axis error with a twice-hidden group:", discrepancy)
    assert discrepancy < 1e-6


def main():
    k = 1.0
    xyz = np.array([
        [-0.75, 0.85, -2 * math.pi],
        [0.00, 0.00,  0.50],
        [1.20, 0.30,  0.50 + 4 * math.pi],
        [1.85, -0.6, -0.15],
    ])
    masses = np.array([0.6, 0.9, 1.5, 0.25])
    m, mixed = angular_jet(xyz, masses, k)
    out, weights = retrieve(m, mixed, k)
    print("largest site-coordinate error:", np.max(np.abs(out - xyz)))
    print("largest weight error:", np.max(np.abs(weights - masses)))
    assert np.max(np.abs(out - xyz)) < 1e-10
    assert np.max(np.abs(weights - masses)) < 1e-10

    # In the sharp example, real tangent order is twice depth-moment order.
    for upper in range(1, 9):
        degree = 2 * upper - 1
        coefficients = [(-1) ** j * math.comb(degree, j) for j in range(degree + 1)]
        for power in range(degree):
            assert sum(c * j**power for j, c in enumerate(coefficients)) == 0
        first = sum(c * j**degree for j, c in enumerate(coefficients))
        assert first == (-1) ** degree * math.factorial(degree)
    print("exact sharpness checks passed for 1 through 8 positive atoms per alternative")


if __name__ == "__main__":
    main()
    fixed_axis_collision_test()
